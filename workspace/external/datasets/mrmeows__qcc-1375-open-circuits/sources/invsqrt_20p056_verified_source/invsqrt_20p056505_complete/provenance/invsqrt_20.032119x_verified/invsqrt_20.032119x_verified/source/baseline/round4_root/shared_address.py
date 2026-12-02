"""Replace independent exact address products by shared output fanout."""
from pathlib import Path
import json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'radical_phase'),str(ROOT/'qubit')]
import address_helpers as A
from implicit_curvature import parity_product_gates
ORIGINAL=A.transform
CERTIFICATE=ROOT/'round4_root/address_joint.json'

def transform(lines,certificate,targets=None,early=True):
 cert=json.loads(CERTIFICATE.read_text())
 out,report=ORIGINAL(lines,cert,targets,early)
 wiremap=report['coefficient_wire_map']
 def phys(q):return wiremap.get(q,q)
 old=[];new=[]
 for s in cert['decode_steps']:
  if 'cx' in s:
   a,b=s['cx'];old.append(f'CX q{a} q{b}');continue
  r=s['relation'];target=r['target']
  for a,b in r['products']:old+=parity_product_gates(target,[phys(q) for q in a],[phys(q) for q in b],[])
  if r['constant']:old.append(f'X q{target}')
  old += [f'CX q{phys(q)} q{target}' for q in r['linear']]
 for p in cert['joint_products']:
  target,*others=p['targets']
  # CNOT conjugation adds the new product to every chosen target, while
  # cancelling any pre-existing value of the first target in the others.
  fanout=[f'CX q{target} q{q}' for q in others]
  new+=fanout+parity_product_gates(target,[phys(q) for q in p['left']],[phys(q) for q in p['right']],[])+fanout
 for s in cert['decode_steps']:
  if 'cx' in s:
   a,b=s['cx'];new.append(f'CX q{a} q{b}');continue
  r=s['relation'];target=r['target']
  if r['constant']:new.append(f'X q{target}')
  new += [f'CX q{phys(q)} q{target}' for q in r['linear']]
 hits=[i for i in range(len(out)-len(old)+1) if out[i:i+len(old)]==old]
 assert len(hits)==1,hits
 start=hits[0];out=out[:start]+new+out[start+len(old):]
 report.update(extra_toffolis=cert['total_toffolis'],joint_products=len(cert['joint_products']),joint_certificate=cert,
               replaced_decode_ops=len(old),joint_decode_ops=len(new),joint_decode_start=start,
               shared_product_savings=cert['independent_toffolis']-cert['total_toffolis'])
 return out,report
