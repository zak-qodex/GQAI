"""Joint output-parity and sequential exact inverse-address synthesis."""
from pathlib import Path
import argparse,itertools,json,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase')]
import address_quadratic as A
from address_probe import LW
OUT=ROOT/'round4_root'
MASK=(1<<256)-1

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--seconds',type=float,default=20);ap.add_argument('--parities',action='store_true');a=ap.parse_args()
 data=json.loads((ROOT/'qubit/tables.json').read_text());V={q:sum(int(v)<<i for i,v in enumerate(data[str(q)]['values'])) for q in LW}
 for j in range(8):V[14+j]=sum(((i>>j)&1)<<i for i in range(256))
 hc=json.loads((ROOT/'radical_newton/address_helper_scratch.json').read_text())
 def parity(terms):
  out=0
  for q in terms:out^=V[q]
  return out
 for h in hc['helpers']:V[h['target']]=parity(h['left'])&parity(h['right'])
 variables=LW+[1000,1001,1002];remaining=list(range(14,22));steps=[];metadata=[]
 for stage in range(8):
  n=len(variables);lin={};A.add(lin,MASK,1<<n)
  for i,q in enumerate(variables):A.add(lin,V[q],1<<i)
  assert len(lin)==n+1
  pairs=list(itertools.combinations(range(n),2));qb={};ker=[]
  for k,(i,j) in enumerate(pairs):
   v,_=A.reduce(lin,V[variables[i]]&V[variables[j]]);v,co=A.add(qb,v,1<<k)
   if not v:ker.append(co)
  candidates=[]
  masks=range(1,1<<len(remaining)) if a.parities else [1<<i for i in range(len(remaining))]
  for subset in masks:
   target=parity([q for i,q in enumerate(remaining) if subset>>i&1]);v,_=A.reduce(lin,target);v,co=A.reduce(qb,v)
   if not v:candidates.append((subset,target,co))
  assert candidates
  inp=OUT/f'seq_stage{stage}.txt';out=OUT/f'seq_stage{stage}.result'
  rows=[f'{n} {len(ker)} {len(candidates)}']
  rows+=[' '.join(map(str,A.matrix(k,pairs,n))) for k in ker]
  rows+=[' '.join(map(str,A.matrix(co,pairs,n))) for _,_,co in candidates]
  inp.write_text('\n'.join(rows)+'\n')
  subprocess.run([str(OUT/'minrank'),str(inp),str(out),str(a.seconds),str(423000+stage)],check=True,stderr=(OUT/f'seq_stage{stage}.log').open('w'))
  lines=out.read_text().splitlines();solutions=[list(map(int,l.split())) for l in lines[1:]]
  choice=min(range(len(solutions)),key=lambda j:(solutions[j][0],candidates[j][0].bit_count(),j))
  subset,truth,_=candidates[choice];rank,*mat=solutions[choice];pm=0
  for k,(i,j) in enumerate(pairs):
   if mat[i]>>j&1:pm|=1<<k
  terms,diag=A.factor(pm,pairs,n);residual=truth
  for k,(i,j) in enumerate(pairs):
   if pm>>k&1:residual^=V[variables[i]]&V[variables[j]]
  bad,linear=A.reduce(lin,residual);assert not bad;linear^=diag
  def names(m):return [q for i,q in enumerate(variables) if m>>i&1]
  function=[q for i,q in enumerate(remaining) if subset>>i&1];target=function[0]
  r=dict(target=target,function=function,products=[[names(x),names(y)] for x,y in terms],linear=names(linear),constant=bool(linear>>n&1),toffolis=len(terms),rank=rank)
  check=(MASK if r['constant'] else 0)^parity(r['linear'])
  for x,y in r['products']:check^=parity(x)&parity(y)
  assert check==truth
  steps.append(dict(relation=r));V[target]=truth;variables.append(target);remaining.remove(target)
  md=dict(stage=stage,target=target,function=function,toffolis=len(terms),n=n,kernel=len(ker),candidates=len(candidates),attempts=int(lines[0].split()[2]))
  metadata.append(md);print(json.dumps(md),flush=True)
  # The remaining target functions may contain earlier chosen physical wires;
  # V records that change of basis. Restore the requested input basis at end.
 # Triangular parity choices reference only later-decoded physical wires.
 for step in reversed(steps[:]):
  r=step['relation']
  for q in r['function'][1:]:steps.append({'cx':[q,r['target']]});V[r['target']]^=V[q]
 for j in range(8):assert V[14+j]==sum(((i>>j)&1)<<i for i in range(256))
 cert=dict(park=list(range(14,22)),helpers=hc['helpers'],decode_steps=steps,helper_toffolis=3,total_toffolis=3+sum(s['relation']['toffolis'] for s in steps if 'relation' in s),verified_addresses=256,metadata=metadata)
 (OUT/'address_sequential.json').write_text(json.dumps(cert,indent=2)+'\n');print('TOTAL',cert['total_toffolis'],flush=True)

if __name__=='__main__':main()
