#!/usr/bin/env python3
"""Reproduce the structural address-parking candidate from the reflected base.

The reflection-normalized 76-qubit circuit is an input.  No verified circuit
or delivery file is overwritten.  This script emits a new binary KMB plus
readable stages and exact transformation certificates beside the output.
"""
from pathlib import Path
import argparse,hashlib,json,sys
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path[:0]=[str(ROOT/'official/kickmix'),str(ROOT/'radical_linear'),str(HERE)]
import kickmix as km
import phase_flags_generic,phase_address_park,curvature_generic,address_park,lookup_flag_park
import parked_input_allocator

def build(source,certificate,both_phase=False,lookup_bridge=False,curvature_extra=None,phase_lword=None,
          lookup_one=False,late_lword=None,direct_curvature=None):
    L=source.splitlines();report={}
    L,report['phase_flags']=phase_flags_generic.transform(L)
    L,report['phase_address']=phase_address_park.transform(L,both_phase)
    if lookup_bridge or lookup_one:L,report['lookup_bridge']=lookup_flag_park.transform(L,one=lookup_one)
    if phase_lword is not None:
        import phase_lword_park
        L,report['phase_lword']=phase_lword_park.transform(L,tuple(phase_lword['parked_lowword_indices']),
                                                       phase_lword['decoder'],phase_lword.get('omit_lookup',False))
    L,report['curvature']=curvature_generic.transform(L,curvature_extra,direct_curvature)
    L,report['address']=address_park.transform(L,certificate)
    if late_lword is not None:
        assert phase_lword is not None
        import phase_lword_delay
        decoder=json.loads(json.dumps(late_lword.get('decoder',late_lword)))
        if direct_curvature is not None and report['address']['renamed_top_lifetime']:
            old=report['curvature']['lookup_next_logical_wire'];new=report['address']['renamed_top_lifetime'][1]
            for r in decoder['relations']:
                r['linear']=[new if q==old else q for q in r['linear']]
                r['products']=[[[new if q==old else q for q in a],[new if q==old else q for q in b]] for a,b in r['products']]
            report['late_lword_control_relabel']={str(old):new}
        L,report['late_lword']=phase_lword_delay.transform(L,phase_lword['decoder'],decoder)
    logical=L[:]
    L,report['allocation']=parked_input_allocator.recolor(L)
    return L,logical,report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--certificate',type=Path,default=HERE/'address_quadratic4.json')
    ap.add_argument('--both-phase',action='store_true');ap.add_argument('--lookup-bridge',action='store_true')
    ap.add_argument('--lookup-one',action='store_true')
    ap.add_argument('--curvature-extra',type=Path);ap.add_argument('--phase-lword-certificate',type=Path)
    ap.add_argument('--late-lword-certificate',type=Path);ap.add_argument('--direct-curvature',type=Path);a=ap.parse_args()
    source=str(km.Circuit.from_file(a.input));cert=json.loads(a.certificate.read_text())
    extra=json.loads(a.curvature_extra.read_text()) if a.curvature_extra else None
    phase_lword=json.loads(a.phase_lword_certificate.read_text()) if a.phase_lword_certificate else None
    late_lword=json.loads(a.late_lword_certificate.read_text()) if a.late_lword_certificate else None
    direct=json.loads(a.direct_curvature.read_text()) if a.direct_curvature else None
    L,logical,r=build(source,cert,a.both_phase,a.lookup_bridge,extra,phase_lword,a.lookup_one,late_lword,direct)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(logical)+'\n')
    a.output.with_suffix('.kmx').write_text('\n'.join(L)+'\n')
    c=km.Circuit('\n'.join(L)+'\n');c.to_file(a.output,format='kmb');s=c.operation_statistics()
    r['summary']={'Q':c.num_qubits,'static_toffoli':s.num_toffoli_like,
                  'fine_rotations':s.num_z_pow(min_clifford_hierarchy_level=4),'T':s.num_t_like,
                  'binary_sha256':hashlib.sha256(a.output.read_bytes()).hexdigest(),
                  'source_text_sha256':hashlib.sha256(source.encode()).hexdigest()}
    a.output.with_suffix('.build.json').write_text(json.dumps(r,indent=2))
    print(json.dumps(r['summary'],indent=2))
