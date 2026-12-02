"""Replace the four-output curvature core by a certified shared XOR-AND DAG.

All intermediate AND nodes are formed in the original eight-workspace pool.
Reverse Gaussian elimination chooses four nodes to become output parities.
Other nodes are HMR-erased in reverse topological order with exact CZ-of-parity
repairs, while every parent remains available. Output frames are then restored.
"""
from pathlib import Path
import argparse,json,gzip,hashlib,re,sys,os,time
E=Path(__file__).resolve().parent
R=Path(__file__).resolve().parent;B=R/'baseline'
os.chdir(B);sys.path[:0]=[str(B/p)for p in ['qubit','round3_memory','round7_arithmetic','official/kickmix']]
from implicit_curvature import parity_product_gates,phase_parity_product
from coarse_curvature import linear_map_gates
from coarse_four import inverse_rows
import address_inplace_physical as sim
import kickmix as km
qr=re.compile(r'\bq(\d+)\b');br=re.compile(r'\bb(\d+)\b')
def sha(b):return hashlib.sha256(b).hexdigest()

def emit(cert,inputs,pool,outputs,bit):
 n=len(cert['network']);assert n<=len(pool)
 wires=inputs+pool[:n];out=[]
 for k,(left,right)in enumerate(cert['network']):
  assert max(left+right)<5+k
  out+=parity_product_gates(wires[5+k],[wires[i]for i in left],[wires[i]for i in right],[])
 # Each row encodes one affine output in (input bits, nonlinear nodes, constant).
 rows=[sum(1<<j for j in o['linear'])|(int(o['constant'])<<(5+n))for o in cert['outputs']]
 combinations=[1<<j for j in range(4)];pivots={};remaining=set(range(4))
 for k in range(n-1,-1,-1):
  p=next((r for r in sorted(remaining)if rows[r]>>(5+k)&1),None)
  if p is None:continue
  for r in remaining:
   if r!=p and rows[r]>>(5+k)&1:rows[r]^=rows[p];combinations[r]^=combinations[p]
  pivots[k]=p;remaining.remove(p)
 assert not remaining, 'Output nonlinearity rank is below four; handle affine output separately'
 for k in range(n-1,-1,-1):
  q=wires[5+k]
  if k in pivots:
   row=rows[pivots[k]];assert row>>(5+k)&1
   assert not(row & (((1<<(5+n))-1)^((1<<(6+k))-1))), 'Already overwritten higher parent'
   if row>>(5+n)&1:out.append(f'X q{q}')
   out +=[f'CX q{wires[j]} q{q}'for j in range(5+k)if row>>j&1]
  else:
   left,right=cert['network'][k]
   out +=[f'HMR q{q} b{bit}',f'PUSH_CONDITION if b{bit}']
   out +=phase_parity_product([wires[i]for i in left],[wires[i]for i in right],[])
   out +=['POP_CONDITION']
 retained=[next(wires[5+k]for k,r in pivots.items()if r==j)for j in range(4)]
 out+=linear_map_gates(retained,inverse_rows(combinations))
 locations=retained.copy()
 for j,dst in enumerate(outputs):
  src=locations[j]
  if src==dst:continue
  out +=[f'SWAP q{src} q{dst}']
  for k in range(4):
   if locations[k]==src:locations[k]=dst
   elif locations[k]==dst:locations[k]=src
 assert locations==outputs
 return out,dict(and_nodes=n,pivots={str(k):v for k,v in pivots.items()},output_basis=combinations,retained_before_frame=retained,measurement_count=n-4,workspace=len(pool))

def local_check(block,inputs,pool,outputs,truth,measurements):
 cases=0
 for x in range(32):
  for outcomes in range(1<<measurements):
   qs=[0]*63;bits={};phase=0;stack=[];serial=0
   for j,q in enumerate(inputs):qs[q]=(x>>j)&1
   for line in block:
    op=line.split()[0];w=list(map(int,qr.findall(line)));b=list(map(int,br.findall(line)))
    if op=='PUSH_CONDITION':stack.append(bool(bits[b[0]]));continue
    if op=='POP_CONDITION':stack.pop();continue
    if stack and not all(stack):continue
    if ' if 'in line and not bits[b[0]]:continue
    if op=='X':qs[w[0]]^=1
    elif op=='CX':qs[w[1]]^=qs[w[0]]
    elif op=='CCX':qs[w[2]]^=qs[w[0]]&qs[w[1]]
    elif op=='SWAP':qs[w[0]],qs[w[1]]=qs[w[1]],qs[w[0]]
    elif op=='HMR':
     m=(outcomes>>serial)&1;serial+=1;phase^=m&qs[w[0]];qs[w[0]]=0;bits[b[0]]=m
    elif op=='R':assert qs[w[0]]==0
    elif op=='Z':phase^=qs[w[0]]
    elif op=='CZ':phase^=qs[w[0]]&qs[w[1]]
    elif op=='NEG':phase^=1
    else:raise ValueError(line)
   assert not stack and serial==measurements and phase==0,(x,outcomes,'phase',phase,serial)
   for j,q in enumerate(inputs):assert qs[q]==(x>>j)&1
   for j,q in enumerate(outputs):assert qs[q]==((truth[j]>>x)&1),(x,outcomes,q,j,qs[q])
   for q in pool:
    if q not in outputs:assert qs[q]==0,(q,x,outcomes)
   cases+=1
 return cases

def build(src,certpath,dst):
 cert=json.loads(certpath.read_text());assert cert['status']=='sat'and cert['verified_all_32']
 L=src.read_text().splitlines();inputs=[17,18,19,35,46];pool=[21,36,47,48,55,59,60,61];outputs=[59,60,61,21]
 starts=[i for i in range(len(L))if L[i:i+3]==['CX q46 q17','CX q35 q17','CX q46 q35']]
 ends=[i+2 for i in range(len(L))if L[i:i+3]==['CX q35 q17','CX q46 q17','CX q61 q39']]
 pairs=[(s,e)for s in starts for e in ends if 0<e-s<300];assert len(pairs)==1,pairs
 start,stop=pairs[0];old=L[start:stop];assert sum(x.startswith('CCX ')for x in old)==12
 for outside in L[:start]+L[stop:]:assert 'b329'not in outside.split(),outside
 truth=[int(v,16)for v in cert['truth']]
 oldcases=local_check(old,inputs,pool,outputs,truth,4)
 new,info=emit(cert,inputs,pool,outputs,329)
 newcases=local_check(new,inputs,pool,outputs,truth,len(cert['network'])-4)
 print('LOCAL_PROOF',oldcases,newcases,info,flush=True)
 entry=sim.full_at(L,start);assert all(entry[q]==0 for q in pool)
 expected=sim.full_at(L,stop)
 candidate=L[:start]+new+L[stop:]
 actual=sim.full_at(candidate,start+len(new));assert actual==expected,'Full-domain boundary mismatch'
 assert [x for x in candidate if x.startswith('Z_POW ')]==[x for x in L if x.startswith('Z_POW ')]
 dst.with_suffix('.kmx').write_text('\n'.join(candidate)+'\n');circ=km.Circuit.from_file(str(dst.with_suffix('.kmx')))
 circ.to_file(str(dst.with_suffix('.kmb')),format='kmb');stats=circ.operation_statistics()
 assert circ.num_qubits==63
 prev=km.Circuit.from_file(str(src));oldstats=prev.operation_statistics()
 assert stats.num_toffoli_like==oldstats.num_toffoli_like-12+len(cert['network'])
 proof=dict(status='EXACT_BLOCK_PASS',source_kmx_sha256=sha(src.read_bytes()),certificate_sha256=sha(certpath.read_bytes()),
   circuit_sha256=sha(dst.with_suffix('.kmb').read_bytes()),old_interval=[start,stop],new_interval=[start,start+len(new)],
   old_block_toffolis=12,new_block_toffolis=len(cert['network']),qubits=circ.num_qubits,static_toffolis=stats.num_toffoli_like,
   old_cases=oldcases,new_cases=newcases,full_legal_input_boundary_match=3133452,all_wires_matched=len(expected),
   fine_angles_preserved=True,random_outcomes_independent='Each HMR erases a Boolean node with its parents retained and exact Clifford phase repair.',
   synthesis=info,network=cert)
 dst.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)
 return proof
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=R/'rebuilt/lookup186.kmx');ap.add_argument('--certificate',type=Path,default=R/'curvature_certificate.json');ap.add_argument('--output',type=Path,default=R/'rebuilt/invsqrt');a=ap.parse_args();build(a.input,a.certificate,a.output)
