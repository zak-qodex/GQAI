"""Targeted 69-to-68 wire trade on the corrected L3 circuit.

Use the existing two-flag bridge through the first table, evict one cached
high-phase product, and replace only remaining peak Gidney carries by MAJ/UMA.
All approximations and calibrated rotation angles remain byte-identical.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'radical_linear'),str(ROOT/'qubit')]
import borrow_allocator as B
import phase_cache_evict
import carry_trade

def two_flag_bridge(lines):
    # Replace the exact already-present one-flag bridge by its existing
    # two-flag version, without re-running any coefficient transformations.
    starts=[]
    first_rotation=next(i for i,l in enumerate(lines) if l.startswith('Z_POW '))
    for i in range(first_rotation):
        if lines[i:i+3]==['CX q43 q44','CX q44 q0','CX q43 q0'] and lines[i+3].startswith('HMR q43 b'):
            bit=lines[i+3].split()[2]
            if lines[i+4:i+7]==['X q0',f'CZ q44 q0 if {bit}','X q0']:
                starts.append((i,bit))
    assert len(starts)==1,starts
    start,bit=starts[0]
    short=['R q43','X q0','CCX q44 q0 q43','X q0','CX q43 q44','CX q44 q0']
    stops=[i for i in range(start+7,len(lines)-len(short)+1) if lines[i:i+len(short)]==short]
    assert len(stops)==1,stops
    stop=stops[0]
    assert not any(set(B.qs(l))&{0,1,2,41,42,43,44} for l in lines[start+7:stop])
    extra_park=['R q43','X q42','X q44','CCX q42 q44 q43','X q43','X q42','X q44',
                'CX q42 q1','CX q44 q2',f'HMR q42 {bit}',f'CZ q43 q1 if {bit}',
                f'HMR q44 {bit}',f'CZ q43 q2 if {bit}']
    long=['R q42','CCX q43 q1 q42','R q44','CCX q43 q2 q44',f'HMR q43 {bit}',
          f'Z q42 if {bit}',f'Z q44 if {bit}',f'CZ q42 q44 if {bit}',
          'CX q42 q1','CX q44 q2']+short
    out=lines[:start+7]+extra_park+lines[start+7:stop]+long+lines[stop+len(short):]
    return out,dict(start=start,stop=stop,extra_toffolis=3)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    original=Path(a.input).read_text();lines=original.splitlines()
    phase=[l for l in lines if l.startswith('Z_POW ')]
    lines,bridge=two_flag_bridge(lines)
    lines,cache=phase_cache_evict.transform(lines)
    p=Path(a.output)
    p.with_suffix('.before_carries.kmx').write_text('\n'.join(lines)+'\n')
    print('before carry trade',max(B.live_count(lines)),bridge,cache,flush=True)
    lines,trade=carry_trade.transform(lines,68)
    # Allocation changes wire names; angle strings and order remain exact.
    assert [l.split()[-1] for l in lines if l.startswith('Z_POW ')]==[l.split()[-1] for l in phase]
    p.with_suffix('.kmx').write_text('\n'.join(lines)+'\n')
    import kickmix as km
    c=km.Circuit('\n'.join(lines)+'\n');c.to_file(str(p.with_suffix('.kmb')),format='kmb')
    report=dict(source=a.input,source_sha256=hashlib.sha256(original.encode()).hexdigest(),
                bridge=bridge,cache_eviction=cache,carry_trade=trade,
                Q=c.num_qubits,static_toffolis=c.operation_statistics().num_toffoli_like,
                extra_toffolis=4+trade['extra_toffolis'])
    p.with_suffix('.memory.json').write_text(json.dumps(report,indent=2))
    print('RESULT',json.dumps(report),flush=True)
