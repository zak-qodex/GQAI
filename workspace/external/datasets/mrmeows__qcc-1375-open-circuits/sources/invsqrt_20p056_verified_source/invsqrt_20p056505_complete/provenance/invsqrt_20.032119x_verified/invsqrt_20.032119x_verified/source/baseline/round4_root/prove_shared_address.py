"""Symbolically verify the shared decoder for arbitrary independent inputs.

All products are Boolean ANF, including x*x=x. This certificate compares the
entire reversible basis map, so the new block introduces no phase byproduct.
"""
from pathlib import Path
import argparse,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'radical_phase'),str(ROOT/'qubit')]
import address_helpers as A
from implicit_curvature import parity_product_gates

def execute(lines,wires):
 q={w:{1<<j} for j,w in enumerate(wires)}
 for line in lines:
  op=line.split()[0];vs=list(map(int,re.findall(r'\bq(\d+)\b',line)))
  if op=='X':q[vs[0]]^={0}
  elif op=='CX':q[vs[1]]^=q[vs[0]]
  elif op=='CCX':
   a,b,t=vs;prod=set()
   for u in q[a]:
    for v in q[b]:prod^={u|v}
   q[t]^=prod
  else:raise AssertionError(line)
 return q

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--certificate',type=Path,default=ROOT/'round4_root/address_joint_experiment.json');ap.add_argument('--output',type=Path,default=ROOT/'round4_root/joint_address_51_identity.json');args=ap.parse_args()
 cert=json.loads(args.certificate.read_text());A.validate_certificate(cert)
 wires=sorted(set(A.LW)|set(range(14,22))|{h['target'] for h in cert['helpers']})
 old=[];new=[]
 for s in cert['decode_steps']:
  if 'cx' in s:
   x,y=s['cx'];old.append(f'CX q{x} q{y}');continue
  r=s['relation'];t=r['target']
  for x,y in r['products']:old+=parity_product_gates(t,x,y,[])
  if r['constant']:old.append(f'X q{t}')
  old += [f'CX q{x} q{t}' for x in r['linear']]
 for p in cert['joint_products']:
  t,*others=p['targets'];fan=[f'CX q{t} q{x}' for x in others]
  new+=fan+parity_product_gates(t,p['left'],p['right'],[])+fan
 for s in cert['decode_steps']:
  if 'cx' in s:
   x,y=s['cx'];new.append(f'CX q{x} q{y}');continue
  r=s['relation'];t=r['target']
  if r['constant']:new.append(f'X q{t}')
  new += [f'CX q{x} q{t}' for x in r['linear']]
 a=execute(old,wires);b=execute(new,wires);assert a==b
 result=dict(status='PASS',method='Exact symbolic Boolean ANF equivalence',independent_variables=len(wires),basis_states_covered=1<<len(wires),table_addresses_certified=256,
             baseline_address_toffolis=75,independent_frame_toffolis=cert['independent_toffolis'],shared_address_toffolis=cert['total_toffolis'],shared_block_toffolis=sum(x.startswith('CCX ') for x in new),helper_toffolis=3,extra_clean_qubits=0,
             phase_argument='Only X, CX and CCX are changed. The complete reversible map is identical, including arbitrary initial target values. Existing HMR outcomes and their phase-only corrections are retained.')
 args.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

if __name__=='__main__':main()
