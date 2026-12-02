"""Resource-only contract checks; these are not chemistry submissions."""
import json,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
ROOT=Path(__file__).resolve().parents[1];BASE=(ROOT/'compiler') if (ROOT/'compiler/official').is_dir() else ROOT.parent
OFF=BASE/'official'
sys.path[:0]=[str(OFF/'kickmix'),str(OFF)]
import kickmix as km
from dfthcsos.verify import resource_costs,heuristic_costs
from dfthcsos.scoreinfra.circuits import load_circuits,register_layout

def main():
    inp=SimpleNamespace(w=np.zeros((10,129,60)),num_orbitals=76)
    b=km.CircuitBuilder();b.create_quantum_register(11,'selection')
    for j in range(4):b.create_quantum_register(8,f'word_{j}')
    qs=list(b.alloc_qubits(304))
    # Nonempty identity on the final allocated wire ensures width is explicit.
    b.x(qs[-1]);b.x(qs[-1]);c=b.finish_circuit()
    rs=resource_costs(inp,[c]*19,8,0)
    assert c.num_qubits==347 and not rs['angles_within_cap']
    family=load_circuits((ROOT/'run/combined_existing') if (ROOT/'run/combined_existing').is_dir() else ROOT.parent/'dfthcsos');layout=register_layout(family)
    current=resource_costs(inp,family,8,10412)
    report=dict(status='CONTRACT_PREFLIGHT_ONLY',shared_temporary_formula='max(outer_temp,inner_temp,angle_temp)',
        scratch_lifetime='All non-selection/non-word qubits begin and end each ANGLE call in zero',
        borrow_304=dict(angle_width=c.num_qubits,global_Q_if_cap_were_ignored=rs['qubits'],angles_within_cap=rs['angles_within_cap']),
        current=dict(Q=current['qubits'],angle_width=current['angles_qubits'],address=11,targets=32,max_legal_scratch=85,
                     actual_scratch=current['angles_temporary_qubits'],additional_scratch_without_changing_layout=0),
        pair_sharing=dict(already_joint_word_count=layout.batch_size,forward_calls=19,reverse_calls=19,
            actual_lookup_T=10412,new_saving_established=0,
            reason='Four words already share one oracle; workspace is reset at each call and 128 total ANGLE qubits remain mandatory'))
    (ROOT/'results/workspace_check.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
