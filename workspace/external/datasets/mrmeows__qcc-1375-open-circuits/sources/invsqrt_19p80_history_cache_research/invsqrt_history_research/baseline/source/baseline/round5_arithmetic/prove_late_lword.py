#!/usr/bin/env python3
"""Verify the emitted delayed-L circuit against its original checkpoint."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase')]
from address_probe import states_at,N
QRE=re.compile(r'\bq(\d+)\b')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    args=ap.parse_args()
    source=args.input.read_text();output=args.output.read_text()
    report=json.loads(args.output.with_suffix('.json').read_text())
    assert hashlib.sha256(source.encode()).hexdigest()==report['source_sha256']
    assert hashlib.sha256(output.encode()).hexdigest()==report['output_sha256']
    a=source.splitlines();b=output.splitlines();targets=set(report['targets'])
    start,stop,late,new_checkpoint=(report[k]for k in ('old_start','old_stop','new_before','new_checkpoint'))
    assert a[:start]==b[:start]
    middle=a[stop:late]
    assert not any(targets&set(map(int,QRE.findall(line)))for line in middle)
    assert b[start:start+len(middle)]==middle
    assert b[new_checkpoint:]==a[late:]
    old_decoder=a[start:stop];new_decoder=b[start+len(middle):new_checkpoint]
    assert all(line.split()[0]in ('X','CX','CCX')for line in old_decoder+new_decoder)
    assert sum(line.startswith('CCX ')for line in old_decoder)==report['old_toffolis']
    assert sum(line.startswith('CCX ')for line in new_decoder)==report['new_toffolis']
    initial=states_at(a,start)
    assert all(initial[q]==0 for q in targets)
    expected=states_at(a,late);actual=states_at(b,new_checkpoint)
    assert expected==actual
    assert [l for l in a if l.startswith('HMR ')]==[l for l in b if l.startswith('HMR ')]
    assert [l for l in a if l.startswith('Z_POW ')]==[l for l in b if l.startswith('Z_POW ')]
    proof=dict(status='PASS',verified_legal_inputs=N,all_wires_equal_at_checkpoint=True,
               omitted_targets_zero_before_inner=True,inner_never_reads_omitted_targets=True,
               only_replaced_gates=['X','CX','CCX'],rotations_identical=True,
               measurements_identical=True,old_toffolis=report['old_toffolis'],
               new_toffolis=report['new_toffolis'],source_sha256=report['source_sha256'],
               output_sha256=report['output_sha256'],
               coherence_argument='Both replaced blocks contain only permutation gates with unit amplitude. Exact equality on every legal basis input and all workspace wires therefore preserves the complete coherent operation and its existing measurement-phase repairs.')
    args.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2))


if __name__=='__main__':main()
