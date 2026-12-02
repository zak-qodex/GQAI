#!/usr/bin/env python3
"""Compare late decoder control functions between two unallocated sources."""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_linear'),str(ROOT/'radical_phase')]
from phase_lword_delay import checkpoints
from address_probe import states_at,N

def read_decoder(path):
    value=json.loads(Path(path).read_text());return value.get('decoder',value)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('early');ap.add_argument('report');ap.add_argument('output');a=ap.parse_args()
    oldlines=(ROOT/'radical_phase/structural71_precarry.logical.kmx').read_text().splitlines()
    oldearly=read_decoder(ROOT/'radical_linear/both_reflect_lookup_phasepark_l1_omit.phase_lword.json')
    oldlate=checkpoints(oldlines,oldearly)[2];old=states_at(oldlines,oldlate)
    lines=Path(a.input).read_text().splitlines();early=read_decoder(a.early)
    late=checkpoints(lines,early)[2];new=states_at(lines,late)
    report=json.loads(Path(a.report).read_text());address=report['address']
    top=address.get('hoisted_top_wire')
    if top is None and address.get('renamed_top_lifetime'):top=address['renamed_top_lifetime'][1]
    if top is None:top=54
    cert=read_decoder(ROOT/'radical_linear/structural69_delayed_l3seq.late_lword.json')
    used=set()
    for r in cert['relations']:
        used.update(r['linear'])
        for l,rr in r['products']:used.update(l);used.update(rr)
    diffs=[];mapping={116:top};mask=(1<<N)-1
    for q in sorted(used-{-1}):
        n=mapping.get(q,q)
        if n<len(new) and old[q]==new[n]:continue
        matches=[j for j,v in enumerate(new) if v==old[q]]
        complements=[j for j,v in enumerate(new) if v^mask==old[q]]
        bad=old[q]^(new[n] if n<len(new) else 0)
        diffs.append(dict(old=q,mapped=n,matching=matches,complement=complements,
                          failing_inputs=bad.bit_count(),first_failing_x=(bad&-bad).bit_length()))
    out=dict(old_late=oldlate,new_late=late,top=top,controls=len(used-{-1}),differences=diffs)
    Path(a.output).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
