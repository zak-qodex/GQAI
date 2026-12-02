#!/usr/bin/env python3
"""Park one L coefficient across C2/inner arithmetic with exact phase repair."""
from pathlib import Path
import argparse,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/'round6_arithmetic')]
import refine_l6_extensions as E
import refine_l6_joint as J
L=E.L
SOURCE=ROOT/'round6_arithmetic/l6_regroup5_f0_joint.logical.kmx'
LATE_CERT=ROOT/'round6_arithmetic/l6_regroup5_f0_joint.certificate.json'

def match(lines,needle):
    matches=[i for i in range(len(lines)-len(needle)+1)if lines[i:i+len(needle)]==needle]
    assert len(matches)==1,matches
    return matches[0]

def transform(lines,front,late,missing):
    canonical=SOURCE.read_text().splitlines();needle=canonical[7979:8781]
    start=match(lines,needle);stop=start+len(needle)
    anchor=J.gates(json.loads(LATE_CERT.read_text()));restore=match(lines,anchor)
    assert stop<=restore and not any(missing in L.qs(l)for l in lines[stop:restore])
    assert all(missing not in p['left']+p['right']for p in front['joint_products'])
    assert all(missing not in p['linear']for p in front['affine'])
    assert all(missing not in u+v for u,v in late['products'])and missing not in late['linear']
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    newfront=J.gates(front);newlate=L.gates(late)
    entry=E.states_at(lines,start);oldfront=E.run_pure(entry,needle)
    parked=entry[:];parked[missing]=0;actual=E.run_pure(parked,newfront)
    expected=oldfront[:];expected[missing]=0;assert actual==expected
    restored=E.states_at(lines,restore);parked=restored[:];parked[missing]=0
    assert E.run_pure(parked,newlate)==restored
    assert entry[missing]==restored[missing]
    out=lines[:start]+[f'HMR q{missing} b{bit}']+newfront+lines[stop:restore]+newlate+[f'Z q{missing} if b{bit}']+lines[restore:]
    assert [l for l in out if l.startswith('Z_POW ')]==[l for l in lines if l.startswith('Z_POW ')]
    proof=dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=E.N,missing_L=missing,
               source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
               output_sha256=hashlib.sha256(('\n'.join(out)+'\n').encode()).hexdigest(),
               front_start=start,front_stop=stop,restore_before=restore,
               old_front_toffolis=10,new_front_toffolis=front['toffolis'],late_toffolis=late['toffolis'],
               extra_toffolis=front['toffolis']+late['toffolis']-10,
               front_all_wire_gate_identity=True,late_all_wire_gate_identity=True,
               parked_wire_untouched_between_blocks=True,
               independent_measurement_phase_coefficient_cancels=True,measurement_bit=bit,
               numerical_angles_unchanged=True,
               phase_argument='The uniformly random HMR sign is m times the original coefficient bit. That coefficient is restored exactly before Z conditioned on m; the two phase coefficients agree on every legal input.')
    return out,proof

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=SOURCE)
    ap.add_argument('--front',type=Path,default=Path('/dev/shm/invsqrt_3643313ad9c4/arithmetic/l7_front_fits.json'))
    ap.add_argument('--late',type=Path,default=ROOT/'round6_arithmetic/l7_literal_probe.json')
    ap.add_argument('--missing',type=int,default=63)
    ap.add_argument('--output',type=Path,default=Path('/dev/shm/invsqrt_3643313ad9c4/arithmetic/l7_q63'))
    a=ap.parse_args();front=json.loads(a.front.read_text())['certificates'][str(a.missing)]
    late=next(r['relation']for r in json.loads(a.late.read_text())['results']if r['target']==a.missing)
    out,proof=transform(a.input.read_text().splitlines(),front,late,a.missing)
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(out)+'\n')
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print('RESULT',json.dumps(proof),flush=True)

if __name__=='__main__':main()
