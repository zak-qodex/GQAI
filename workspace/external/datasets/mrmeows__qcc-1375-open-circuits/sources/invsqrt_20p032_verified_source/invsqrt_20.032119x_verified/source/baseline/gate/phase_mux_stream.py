#!/usr/bin/env python3
"""Two-buffer phase multiplexing with deferred, shared measurement repair.

Let f_i be a raw phase-read bit and s the one-bit output shift. Keep only
s*f_(i-1), compute f_i into the second buffer, and CSWAP the buffers when
s=0. The old buffer now holds (1-s)*f_i+s*f_(i-1), the desired rotation bit;
the other buffer holds s*f_i for the next read. Rotate and X-measure the
old buffer. No third output temporary is required.

If outcomes are m_i, including final masked-buffer erasure m_(n), the total
measurement byproduct is XOR_i [m_i*f_i + (m_i XOR m_(i+1))*s*f_i].
Each raw f_i is quadratic, with every nonlinear monomial containing one of
two shared selector flags. Computing s AND each selector once makes every
repair term Clifford. The pass adds two Toffolis in total.
"""
from pathlib import Path
import re,argparse,json,sys
QRE=re.compile(r'\bq(\d+)\b')
def qs(l):return list(map(int,QRE.findall(l)))
def poly_mul(a,b):
 out=set()
 for aa in a:
  for bb in b:
   m=aa|bb
   if m in out:out.remove(m)
   else:out.add(m)
 return out

def raw_polynomial(block,target):
 n=1+max(max(qs(l),default=0) for l in block)
 p=[{1<<q} for q in range(n)];p[target]=set();initial=[set(v) for v in p]
 for l in block:
  op=l.split()[0];v=qs(l)
  if op=='R':assert v==[target] and not p[target]
  elif op=='X':p[v[0]]^={0}
  elif op=='CX':p[v[1]]^=p[v[0]]
  elif op=='CCX':p[v[2]]^=poly_mul(p[v[0]],p[v[1]])
  else:raise ValueError('Unsupported raw computation '+l)
 assert all(p[q]==initial[q] for q in range(n) if q!=target)
 assert all(m and m.bit_count()<=2 for m in p[target])
 return p[target]

def transform(L):
 # Locate the unmodified second-phase read program by its unique first mux.
 first=next(i for i in range(len(L)-2) if L[i:i+3]==['R q72','CX q71 q72','CCX q41 q71 q72'])
 start=max(i for i in range(first) if L[i]=='R q71')
 stop=next(i for i in range(first,len(L)) if L[i]=='CSWAP q58 q49 q60')
 rotations=[i for i in range(start,stop) if L[i].startswith('Z_POW ')]
 specs=[]
 for ix,r in enumerate(rotations):
  readtarget=qs(L[r])[0]
  muxstart=max(i for i in range(start,r) if L[i]==f'R q{readtarget}')
  rawstart=max(i for i in range(start,muxstart) if L[i] in ['R q71','R q72'])
  rawtarget=qs(L[rawstart])[0]
  block=L[rawstart:muxstart]
  poly=raw_polynomial(block,rawtarget)
  for term in poly:
   if term.bit_count()==2:
    assert bool(term&(1<<43))^bool(term&(1<<59)),(ix,term)
  specs.append(dict(rawtarget=rawtarget,block=block,poly=poly,angle=L[r].split()[2]))
 assert len(specs)==29
 assert [s['rawtarget'] for s in specs]==[71 if i%2==0 else 72 for i in range(len(specs))]
 bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 body=[]
 # q72 is initially zero and serves as masked f_-1=0.
 body.append('R q72')
 for i,s in enumerate(specs):
  current=s['rawtarget'];old=72 if current==71 else 71
  body.extend(s['block'])
  body.extend(['X q41',f'CSWAP q41 q{old} q{current}','X q41',f'Z_POW q{old} {s["angle"]}',f'HMR q{old} b{bit+i}'])
 last=specs[-1]['rawtarget'];body.append(f'HMR q{last} b{bit+len(specs)}')
 # Both buffers are now clean; reuse them for the two shared cubic controls.
 body.extend(['R q71','CCX q41 q43 q71','R q72','CCX q41 q59 q72'])
 def repair(poly,cond,controlled=False):
  out=[]
  for term in sorted(poly):
   v=[j for j in range(78) if term>>j&1]
   if not controlled:
    out.append(('Z' if len(v)==1 else 'CZ')+' '+ ' '.join(f'q{q}' for q in v)+f' if b{cond}')
   elif len(v)==1:
    assert v[0]!=41
    out.append(f'CZ q41 q{v[0]} if b{cond}')
   else:
    flag=43 if 43 in v else 59;data=next(q for q in v if q!=flag);cache=71 if flag==43 else 72
    assert data not in [41,43,59,71,72]
    out.append(f'CZ q{cache} q{data} if b{cond}')
  return out
 # Do the m_i terms before overwriting any outcomes with adjacent parity.
 for i,s in enumerate(specs):body.extend(repair(s['poly'],bit+i))
 for i,s in enumerate(specs):
  body.append(f'BIT_INVERT b{bit+i} if b{bit+i+1}')
  body.extend(repair(s['poly'],bit+i,True))
 tmpbit=bit+len(specs)+1
 body.extend([f'HMR q71 b{tmpbit}',f'CZ q41 q43 if b{tmpbit}',f'HMR q72 b{tmpbit}',f'CZ q41 q59 if b{tmpbit}'])
 out=L[:start]+body+L[stop:]
 report=dict(start=start,stop=stop,new_stop=start+len(body),rotations=len(specs),extra_toffolis=2,old_buffers=[71,72,75],new_buffers=[71,72],raw_polynomials=[[[q for q in range(78) if m>>q&1] for m in sorted(s['poly'])] for s in specs])
 return out,report

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
 L=Path(a.input).read_text().splitlines();out,report=transform(L)
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.json').write_text(json.dumps(report,indent=2))
 print({k:v for k,v in report.items() if k!='raw_polynomials'})
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print(c.num_qubits,c.operation_statistics())
 sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qubit'))
 import optimize_memory as M
 lc=M.live_count(out);print('second_phase_peak',max(lc[report['start']:report['new_stop']]),'total_peak',max(lc))
