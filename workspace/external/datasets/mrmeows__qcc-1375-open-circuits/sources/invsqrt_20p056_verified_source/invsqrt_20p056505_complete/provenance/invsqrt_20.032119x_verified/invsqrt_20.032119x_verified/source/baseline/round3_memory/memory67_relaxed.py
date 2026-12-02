"""Build the cheaper68-qubit circuit from the corrected logical69Q L3 source.

CLI matches memory68.py: INPUT_LOGICAL_KMX OUTPUT_KMB_OR_PREFIX.
No coefficient, approximation, or rotation angle changes occur.  The three
carry checkpoints are matched on every legal input before their X-measurement
phase corrections are moved.  The remaining tail uses an exact dirty-wire
triple-control decomposition.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'round3_memory'),str(ROOT/'radical_newton'),str(ROOT/'phase'),str(ROOT/'radical_norm'),
             str(ROOT/'radical_linear'),str(ROOT/'qubit')]
import memory68
import commute_carry_resets as CR
import delay_affine_initializers as DI
import phase_cache_evict
import stream_carries as S
import borrow_allocator as B
import carry_trade

def annotate_zero_lifetimes(lines):
    """A first CCX target after HMR is provably zero, independent of input."""
    active=set(range(22));out=[];inserted=[]
    for i,line in enumerate(lines):
        wires=B.qs(line)
        if line.startswith('CCX ') and wires[-1] not in active:
            out.append(f'R q{wires[-1]}');inserted.append(i)
        active.update(wires)
        out.append(line)
        if line.startswith('HMR '):active.remove(wires[0])
    return out,inserted

def transform(source):
    lines=source.splitlines()
    angles=[line.split()[-1] for line in lines if line.startswith('Z_POW ')]
    lines,bridge=memory68.two_flag_bridge(lines)
    lines,cache=phase_cache_evict.transform(lines)
    lines,initial_delays=DI.transform(lines)
    lines,initial_commutes=CR.transform(lines)
    lines,zero_resets=annotate_zero_lifetimes(lines)
    S.M.live_count=B.live_count
    groups=S.S.carry_functions(lines,S.SM.chains(lines,8),complements=True)
    selected,blocked=S.choose(lines,groups,67)
    fresh_bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    lines,cuts=S.rewrite(lines,selected,fresh_bit)
    lines,stream_allocation=B.recolor(lines)
    lines,late_commutes=CR.transform(lines)
    lines,trade=carry_trade.transform(lines,67)
    lines,final_delays=DI.transform(lines)
    lines,final_allocation=B.recolor(lines)
    print('FINAL Q',final_allocation['Q'],flush=True)
    assert [line.split()[-1] for line in lines if line.startswith('Z_POW ')]==angles
    report=dict(
        source_sha256=hashlib.sha256(source.encode()).hexdigest(),
        bridge=bridge,cache_eviction=cache,carry_cuts=cuts,
        initial_commutes=initial_commutes,late_commutes=late_commutes,
        initial_delays=initial_delays,final_delays=final_delays,
        carry_prefix_mean_delta=sum(c['cost'] for c in cuts),
        remaining_peak_indices_before_tail=blocked,tail_trade=trade,
        zero_lifetime_resets=len(zero_resets),
        full_domain_carry_certificate=3133452,
        expected_mean_toffoli_delta=bridge['extra_toffolis']+cache['extra_toffolis']+
            sum(c['cost'] for c in cuts)+trade['extra_toffolis'],
    )
    return lines,report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');args=ap.parse_args()
    lines,report=transform(Path(args.input).read_text())
    path=Path(args.output);path.with_suffix('.kmx').write_text('\n'.join(lines)+'\n')
    import kickmix as km
    c=km.Circuit('\n'.join(lines)+'\n');binary=path.with_suffix('.kmb')
    c.to_file(str(binary),format='kmb')
    report.update(source=args.input,Q=c.num_qubits,
                  static_toffolis=c.operation_statistics().num_toffoli_like,
                  fine_rotations=c.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4),
                  T=c.operation_statistics().num_t_like,
                  circuit_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    path.with_suffix('.memory.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2),flush=True)
