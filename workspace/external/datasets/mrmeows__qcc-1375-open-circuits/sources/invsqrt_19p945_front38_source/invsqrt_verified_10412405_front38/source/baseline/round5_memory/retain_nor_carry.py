"""Undo the old phase-only NOR carry parking after delay-buffer borrowing.

The retained q68 is untouched through the phase stage. The old HMR and
its reconstruction/phase repair are an identity on the legal subspace.
Keeping the carry therefore removes one unconditional Toffoli and one
unused random outcome. The smaller borrowed-input phase stage can afford
this extra live wire while remaining at66 locally.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase'),str(ROOT/'radical_norm')]
from address_probe import states_at,N
import borrow_allocator as B

def transform(lines):
    phase=lines.index('CSWAP q64 q74 q2')
    park=next(i for i in range(phase-1,-1,-1)if lines[i].startswith('HMR q68 '))
    bit=lines[park].split()[2]
    restore=next(i for i in range(park+1,len(lines))if 68 in B.qs(lines[i]))
    expected=['R q68','X q2','X q55','CCX q2 q55 q68','X q55','X q2',f'Z q68 if {bit}']
    assert lines[restore:restore+7]==expected
    assert [i for i,l in enumerate(lines)if bit in l.split()]==[park,restore+6]
    q=states_at(lines,park);r=states_at(lines,restore);full=(1<<N)-1
    assert q[68]==(full^q[2])&(full^q[55])
    assert q[2]==r[2] and q[55]==r[55] and not r[68]
    out=lines[:park]+lines[park+1:restore]+lines[restore+7:]
    oldcount=B.live_count(lines);newcount=B.live_count(out)
    report=dict(park=park,restore=restore,target=68,formula='NOR(q2,q55)',saved_unconditional_toffolis=1,
                full_domain_identity_check=N,measurement_phase_identity='m*NOR XOR m*NOR = 0',
                old_window_peak=max(oldcount[park:restore+7]),new_window_peak=max(newcount[park:restore-1]),
                old_global_peak=max(oldcount),new_global_peak=max(newcount),source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest())
    return out,report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    out,proof=transform(Path(a.input).read_text().splitlines());p=Path(a.output);p.write_text('\n'.join(out)+'\n');p.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)
