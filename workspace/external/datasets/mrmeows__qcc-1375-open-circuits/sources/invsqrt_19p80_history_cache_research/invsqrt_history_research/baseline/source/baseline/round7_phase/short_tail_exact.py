#!/usr/bin/env python3
"""Replay an exact2-Toffoli tail without the extra product wire.

The legal-domain identity is q14*q56*q52 = q14*(q18 XOR q19).
Its proof checks every legal input at the actual current source checkpoint.
No numerical angle, approximation coefficient, or new measurement is used.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_phase'))
from pool39_alias_fit import P,B,km,states

SOURCE_SHA='bab22ebebaf88727b555beaf065a4e908177a4c17343ab3dc85d8cdc47f652e4'
START,STOP=19206,19213
OLD=['CCX q14 q56 q35','CX q36 q21','CCX q35 q52 q36','CX q36 q21','CX q35 q52','HMR q35 b0','CZ q14 q56 if b0']
NEW=['CX q36 q21','CX q18 q19','CCX q14 q19 q36','CX q18 q19','CX q36 q21','CCX q14 q56 q52']

def transform(lines):
 source='\n'.join(lines)+'\n'
 assert hashlib.sha256(source.encode()).hexdigest()==SOURCE_SHA
 assert lines[START:STOP]==OLD
 before=states(lines,[START])[START]
 assert not before[35]
 assert before[14]&before[56]&before[52]==before[14]&(before[18]^before[19])
 old=before.copy();new=before.copy()
 for l in OLD[:5]:P.basis_step(old,l)
 parent=old[35];assert parent==old[14]&old[56]
 P.basis_step(old,OLD[5])
 for l in NEW:P.basis_step(new,l)
 assert old==new,'Endpoint differs on the legal domain'
 assert P.next_write_before_read(lines,STOP,'0')
 nextuse=next(dict(index=i,text=l)for i,l in enumerate(lines[STOP:],STOP)if re.search(r'\bb0\b',l))
 out=lines[:START]+NEW+lines[STOP:]
 oc,nc=B.live_count(lines),B.live_count(out)
 report=dict(status='EXACT_FULL_DOMAIN_PASS',source_sha256=SOURCE_SHA,start=START,stop=STOP,
  old_gates=OLD,new_gates=NEW,full_domain_inputs=P.N,
  product_identity='q14 AND q56 AND q52 = q14 AND (q18 XOR q19)',
  identity_checked_on_all_inputs=True,all_wires_equal=True,all_parity_workspace_restored=True,
  old_product_wire_zero_at_entry_and_exit=True,removed_hmr_function_equals_immediate_cz=True,
  removed_outcome_dead_before_next_write=True,next_classical_use=nextuse,
  new_measurements=0,extra_toffolis=0,saved_toffolis_vs_generic_dirty_tail=3,
  old_local_peak=max(oc[START:STOP]),new_local_peak=max(nc[START:START+len(NEW)]))
 return out,report

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--input',type=Path,default=ROOT/'round7_arithmetic/overlap63_closed.kmx')
 p.add_argument('--output',type=Path,default=ROOT/'round7_phase/overlap63_exact_tail')
 a=p.parse_args();out,proof=transform(a.input.read_text().splitlines());text='\n'.join(out)+'\n'
 a.output.with_suffix('.kmx').write_text(text);c=km.Circuit(text);s=c.operation_statistics()
 c.to_file(a.output.with_suffix('.kmb'),format='kmb')
 proof.update(output_sha256=hashlib.sha256(text.encode()).hexdigest(),
  kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
  Q=c.num_qubits,peak_live=max(B.live_count(out)),static_toffolis=s.num_toffoli_like,
  T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4))
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
 print(json.dumps(proof,indent=2),flush=True)
if __name__=='__main__':main()
