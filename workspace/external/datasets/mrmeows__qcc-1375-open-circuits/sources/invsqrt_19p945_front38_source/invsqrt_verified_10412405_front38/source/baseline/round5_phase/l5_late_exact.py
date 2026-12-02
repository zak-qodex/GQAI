#!/usr/bin/env python3
"""Delay all five omitted L coefficients using frozen exact certificates.

No curvature blocks, phase instructions, or measurement lifetimes change.
The old 25-Toffoli restore is replaced after inner arithmetic by the exact
11-Toffoli q27 decoder followed by the existing 28-Toffoli L4 decoder.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'round5_phase'))
import l6_exact as L

CERTIFICATE = ROOT / 'round5_phase/l6_exact.certificate.json'


def transform(lines, certificate, source_report):
    source_hash = hashlib.sha256(('\n'.join(lines) + '\n').encode()).hexdigest()
    assert source_hash == certificate['source_sha256']
    original = source_report['structural']['parity_lword']
    start = original['start']
    stop = start + original['new_ops']
    late = certificate['post_inner_source_checkpoint']
    targets = [58, 28, 52, 51, 27]
    assert original['new_toffolis'] == 25
    assert lines[late:late + len(L.NEEDLE)] == L.NEEDLE
    assert not any(set(targets) & set(L.qs(line)) for line in lines[stop:late])
    assert all(line.split()[0] in ('X', 'CX', 'CCX') for line in lines[start:stop])
    q27 = next(r for r in certificate['late_extensions'] if r['target'] == 27)
    assert q27['toffolis'] == 11
    used = set(q27['linear'])
    for left, right in q27['products']:
        used.update(left)
        used.update(right)
    assert not used & set(targets)
    new = L.gates(q27) + L.D.gates(certificate['late_L4'])
    assert sum(line.startswith('CCX ') for line in new) == 39
    result = lines[:start] + lines[stop:late] + new + lines[late:]
    checkpoint = start + late - stop + len(new)
    expected = L.states_at(lines, late)
    actual = L.states_at(result, checkpoint)
    assert expected == actual, ('Post-inner endpoint mismatch',
                               [q for q in range(len(actual)) if actual[q] != expected[q]])
    # The only deleted and inserted instructions are reversible basis gates.
    # None of the delayed bits is read by the intervening instructions.
    phase_or_measurement = lambda line: line.split()[0] not in ('X', 'CX', 'CCX')
    assert [line for line in lines if phase_or_measurement(line)] == \
        [line for line in result if phase_or_measurement(line)]
    count = lambda source: sum(line.startswith(('CCX ', 'CSWAP ')) for line in source)
    report = dict(source_sha256=source_hash,
                  output_sha256=hashlib.sha256(('\n'.join(result) + '\n').encode()).hexdigest(),
                  certificate=str(CERTIFICATE.relative_to(ROOT)), targets=targets,
                  old_restore_start=start, old_restore_stop=stop,
                  old_post_inner_checkpoint=late, new_post_inner_checkpoint=checkpoint,
                  intervening_instructions_without_target_references=late - stop,
                  old_restore_toffolis=25, new_restore_toffolis=39,
                  old_static_toffolis=count(lines), new_static_toffolis=count(result),
                  toffoli_delta_vs_delayed_L4=11,
                  exact_post_inner_endpoint_inputs=L.N,
                  all_other_wires_equal=True,
                  unchanged_phase_and_measurement_instructions=True,
                  no_new_measurements=True)
    return result, report


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=ROOT / 'round5_phase/l5_late_exact')
    args = ap.parse_args()
    lines = L.SOURCE.read_text().splitlines()
    result, report = transform(lines, json.loads(CERTIFICATE.read_text()),
                               json.loads(L.REPORT.read_text()))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.with_suffix('.logical.kmx').write_text('\n'.join(result) + '\n')
    args.output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
