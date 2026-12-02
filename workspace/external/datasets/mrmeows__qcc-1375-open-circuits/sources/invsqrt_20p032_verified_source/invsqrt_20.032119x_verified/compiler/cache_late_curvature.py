"""Accumulate four future AND values as parities of already-paid operations.

The parity caches add no nonlinear gates. They are erased immediately after
use with uniform X-basis outcomes and a CZ of the original AND parents.
"""
from pathlib import Path
import os,sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];R=ROOT/'source';B=R/'baseline'
os.chdir(B);sys.path[:0]=[str(B/'round7_arithmetic'),str(B/'round6_root'),str(ROOT/'compiler'),str(ROOT/'compiler')]
import address_inplace_physical as I
from affine_reduce import read
from partial_merge_probe import basis,solve
from park_sparse_pair63 import simulate
P=I.P

def main():
 src=ROOT/'compiler/partial_merge3_trimmed.kmx';L=src.read_text().splitlines();ref=(R/'invsqrt.kmx').read_text().splitlines();oldbody=ref[31634:32147]
 hits=[i for i in range(len(L)-len(oldbody)+1)if L[i:i+len(oldbody)]==oldbody];assert len(hits)==1;start=hits[0];end=start+len(oldbody)
 n,nodes,outs=read(ROOT/'compiler/late_curvature_xag.txt');assert n==8
 inputs=[61,59,40,62,60,47,48,55];MASK=(1<<256)-1
 vals=[MASK]+[sum(1<<x for x in range(256)if x>>j&1)for j in range(n)]
 bas=basis(vals);relations=[]
 def ev(expr):
  v=0
  for j in expr:v^=vals[j]
  return v
 for j,(a,b)in enumerate(nodes):
  v=ev(a)&ev(b);c=solve(bas,v);vals.append(v)
  if c is not None:relations.append(dict(node=j,terms=[i for i in range(c.bit_length())if c>>i&1]))
  else:
   # Add this node with its original stable graph index.
   t=v;co=1<<(n+j+1)
   while t:
    k=t.bit_length()-1
    if k in bas:t^=bas[k][0];co^=bas[k][1]
    else:bas[k]=(t,co);break
 assert len(relations)==4
 init=[];replacement=[];by_node={};cacheid={}
 for k,r in enumerate(relations):
  c=63+k;cacheid[r['node']]=c;by_node[r['node']]=r;init.append(f'R q{c}')
  for v in r['terms']:
   if v==0:init.append(f'X q{c}')
   elif v<=n:init.append(f'CX q{inputs[v-1]} q{c}')
 counter=0
 for line in oldbody:
  if not line.startswith('CCX '):replacement.append(line);continue
  a,b,t=map(int,[v[1:]for v in line.split()[1:]])
  watchers=[cacheid[r['node']]for r in relations if n+counter+1 in r['terms']]
  replacement +=[f'CX q{t} q{c}'for c in watchers]
  if counter in by_node:
   c=cacheid[counter];bit=700+counter
   replacement +=[f'CX q{c} q{t}',f'HMR q{c} b{bit}',f'CZ q{a} q{b} if b{bit}']
  else:replacement.append(line)
  replacement +=[f'CX q{t} q{c}'for c in watchers]
  counter+=1
 assert counter==len(nodes)
 body=init+replacement;entry=I.full_at(L,start)+[0]*len(relations)
 oldend,oldphase=simulate(entry,oldbody);newend,newphase=simulate(entry,body)
 assert oldend==newend,'Full-domain quantum endpoint differs'
 assert oldphase==newphase,'Independent HMR phase differs'
 candidate=L[:start]+body+L[end:];before=max(I.B.live_count(candidate));colored,alloc=I.B.recolor(candidate)
 txt='\n'.join(colored)+'\n';out=ROOT/'compiler/partial3_cached_curvature';out.with_suffix('.kmx').write_text(txt)
 circ=I.km.Circuit(txt);circ.to_file(out.with_suffix('.kmb'),format='kmb');s=circ.operation_statistics()
 proof=dict(status='EXACT_ALL_DOMAIN_AND_ALL_INDEPENDENT_PHASES_PASS',all_legal_inputs=P.N,source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),start=start,end=end,
  old_block_toffolis=len(nodes),new_block_toffolis=len(nodes)-len(relations),parity_caches=relations,cache_qubits=len(relations),peak_live_before_recolor=before,
  Q=circ.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),
  kmx_sha256=hashlib.sha256(txt.encode()).hexdigest(),kmb_sha256=hashlib.sha256(out.with_suffix('.kmb').read_bytes()).hexdigest(),official_pass=False)
 out.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)
if __name__=='__main__':main()
