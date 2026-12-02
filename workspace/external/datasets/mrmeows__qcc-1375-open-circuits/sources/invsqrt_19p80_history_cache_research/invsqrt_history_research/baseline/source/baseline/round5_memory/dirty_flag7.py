"""Remove the final clean flag-product helper using a dirty phase echo.

For each repair CZ(D,w) controlled by classical c, apply it before and
after toggling D by a*b. The original dirty contribution cancels:
c*D*w XOR c*(D XOR a*b)*w = c*a*b*w. Restore D with a second CCX.
This costs one extra Toffoli versus computing a clean helper and erasing
it by HMR, but saves its live qubit. No borrowed input is measured.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'radical_norm'))
import borrow_allocator as B

def transform(lines):
    start=lines.index('CCX q74 q60 q75')
    stop=next(i for i in range(start+1,len(lines))if lines[i].startswith('HMR q75 '))
    bit=lines[stop].split()[2]
    assert lines[stop+1]==f'CZ q74 q60 if {bit}'
    middle=lines[start+1:stop]
    assert middle and all(l.startswith('CZ q75 ')and ' if b'in l for l in middle)
    assert all(0 not in B.qs(l)for l in middle)
    assert [i for i,l in enumerate(lines)if bit in l.split()]==[stop,stop+1]
    echo=[B.QRE.sub(lambda m:'q0'if m[1]=='75'else m[0],l)for l in middle]
    replacement=echo+['CCX q74 q60 q0']+echo+['CCX q74 q60 q0']
    # Verify the identity separately for each independent classical outcome
    # and arbitrary values of the controls, dirty wire and phase target.
    for a,b,d,w,c,m in itertools.product((0,1),repeat=6):
        helper=a&b
        old_phase=(c&helper&w)^(m&helper)^(m&a&b)
        dirty=d;new_phase=c&dirty&w;dirty^=a&b
        new_phase^=c&dirty&w;dirty^=a&b
        assert dirty==d and helper==a&b and old_phase==new_phase
    out=lines[:start]+replacement+lines[stop+2:]
    phase_start=next(i for i in range(start,-1,-1)if lines[i]=='CSWAP q64 q74 q2')
    # The full phase starts before its last CSWAP; find its first rotation.
    phase_start=next(i for i,l in enumerate(lines)if l=='CSWAP q64 q74 q2')
    oldcount=B.live_count(lines);newcount=B.live_count(out)
    stage_end=next(i for i in range(stop+2,len(lines))if lines[i]=='CCX q64 q65 q74')
    stage_end=next(i for i in range(stage_end+1,len(lines))if lines[i].startswith('HMR q74 '))+2
    delta=len(replacement)-(stop+2-start)
    proof=dict(start=start,stop=stop+2,dirty_input=0,controls=[74,60],removed_clean_helper=75,
               extra_unconditional_toffolis=1,repair_terms=len(middle),
               arbitrary_boolean_cases_per_independent_repair=64,all_dirty_values_restored=True,
               no_new_measurements=True,phase_identity='c*D*w XOR c*(D XOR a*b)*w = c*a*b*w',
               old_phase_peak=max(oldcount[phase_start:stage_end]),new_phase_peak=max(newcount[phase_start:stage_end+delta]),
               source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest())
    return out,proof

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    out,proof=transform(Path(a.input).read_text().splitlines());p=Path(a.output);p.write_text('\n'.join(out)+'\n');p.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)
