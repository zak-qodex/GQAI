"""Merge both phase passes into one summed word. Experimental candidate."""
from pathlib import Path
import sys,json,re,argparse
from fractions import Fraction
ROOT=Path(__file__).resolve().parents[1]
for p in ['official/kickmix','phase','qubit','radical_norm','radical_phase','radical_linear','radical_newton']:
 sys.path.insert(0,str(ROOT/p))
import numpy as np
import kickmix as km
import address_probe as A
import borrow_allocator as B
import rotation_calibration as RC


def move(a,b):return [f'CX q{a} q{b}',f'CX q{b} q{a}']

def start_transform(lines):
 start=lines.index('HMR q20 b326')
 end=lines.index('HMR q65 b8',start)+1
 assert lines[end-1]=='HMR q65 b8'
 old=[54,55,37,64,38,56,60]
 fresh=1+max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))))
 H=list(range(fresh,fresh+7))
 bridge=['X q42','X q44','CCX q42 q44 q76','X q76','X q42','X q44',
         'CX q42 q1','HMR q42 b0','CX q44 q2','CZ q76 q1 if b0',
         'HMR q44 b0','CZ q76 q2 if b0']
 body=sum([move(a,b) for a,b in zip(old,H)],[])+['HMR q65 b8']+bridge
 before=A.states_at(lines,start);after=A.states_at(lines,end)
 out=lines[:start]+body+lines[end:]
 actual=A.states_at(out,start+len(body))
 assert actual[:len(after)]==after,[i for i,(a,b) in enumerate(zip(actual,after)) if a!=b]
 assert [actual[q] for q in H]==[before[q] for q in old]
 return out,dict(start=start,old_end=end,new_end=start+len(body),high=H,initial_high=old,verified_inputs=A.N)

if __name__=='__main__':
 source=ROOT/'radical_norm/structural69_direct_fixed.logical.kmx'
 lines=source.read_text().splitlines();out,meta=start_transform(lines)
 (ROOT/'round3_phase/merged_start.logical.kmx').write_text('\n'.join(out)+'\n')
 (ROOT/'round3_phase/merged_start.json').write_text(json.dumps(meta,indent=2))
 print(meta,flush=True)
 # Compare actual flags at the low-phase start with normalization shift bits.
 s2=out.index('CCX q64 q58 q69',meta['new_end'])
 state=A.states_at(out,s2)
 xs=np.arange(1,A.N+1,dtype=np.uint32)
 shift=((21-np.floor(np.log2(xs)).astype(int))//2).astype(np.uint32)
 matches=[]
 for j in range(4):
  val=int.from_bytes(np.packbits(((shift>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
  matches.append([q for q,v in enumerate(state) if v==val])
 print('phase2 checkpoint',s2,'flags',matches,flush=True)
 print('live',max(B.live_count(out)),flush=True)

def finish_transform(lines,meta):
 import reference_arithmetic as Ar
 from phase_fused import phase_fused
 from address_park import outer_runs
 H=meta['high'];L=outer_runs(lines)[0][2]
 start=lines.index('CCX q64 q58 q69',meta['new_end'])
 stop=lines.index('CZ q64 q58 if b0',start)+1
 assert stop>start+100
 # phase_fused emits an independent circuit on externally named quantum wires.
 n=1+max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))))
 b=km.CircuitBuilder();ext=b.create_quantum_register(n,name='external')
 top=b.alloc_qubits(1)[0];b.x(top)
 h=km.array([km.q(q) for q in H]+[top])
 Ar.gadd(b,km.array([km.q(L[19])]),h)
 phase_fused(b,[km.q(q) for q in L[1:19]]+list(h),[km.q(q) for q in [41,64,60,65]],-36)
 Ar.gadd(b,km.array([km.q(L[19])]),h,sub=True)
 b.x(top);b.free(top)
 raw=str(b.finish_circuit()).splitlines()
 raw=[l for l in raw if not l.startswith(('REGISTER','APPEND_TO_REGISTER','INFO_TAG'))]
 firstbit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
 raw=[re.sub(r'\bb(\d+)\b',lambda m:'b'+str(firstbit+int(m[1])),l) for l in raw]
 report=json.loads((ROOT/'round3_phase/merged_fit_33.json').read_text());ds=report['deltas'];j=0
 for i,l in enumerate(raw):
  if l.startswith('Z_POW '):
   p=l.split();exponent=Fraction(2)**(j-35)+Fraction(ds[j],1<<63)
   raw[i]=f'Z_POW {p[1]} {RC.exponent_text(exponent)}';j+=1
 assert j==36,j
 raw += [f'HMR q{q} b{i+1}' for i,q in enumerate(H)]
 state=A.states_at(lines,start);want=A.states_at(lines,stop)
 assert state==want,'Source phase not basis identity'
 out=lines[:start]+raw+lines[stop:]
 got=A.states_at(out,start+len(raw))
 assert all(v==want[q] for q,v in enumerate(got[:len(want)]) if q not in H)
 assert all(got[q]==0 for q in H)
 assert all(v==0 for v in got[len(want):])
 return out,dict(start=start,stop=stop,added_lines=len(raw),high=H,low=L,
                 new_fine=33,full_domain_basis_endpoint=A.N)

if __name__=='__main__':
 out,report=finish_transform(out,meta)
 p=ROOT/'round3_phase/merged_raw'
 p.with_suffix('.logical.kmx').write_text('\n'.join(out)+'\n')
 colored,alloc=B.recolor(out)
 c=km.Circuit('\n'.join(colored)+'\n');p.with_suffix('.kmx').write_text(str(c));c.to_file(p.with_suffix('.kmb'),format='kmb')
 report.update(first_phase=meta,allocation=alloc,Q=c.num_qubits,staticT=c.operation_statistics().num_toffoli_like,
               fine_rotations=c.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4))
 p.with_suffix('.json').write_text(json.dumps(report,indent=2))
 print('BUILT',c.num_qubits,c.operation_statistics(),flush=True)
