#!/usr/bin/env python3
"""Build a circuit that parks seven or eight address inputs using AND helpers."""
from pathlib import Path
import argparse, hashlib, json, sys
ROOT=Path(__file__).resolve().parents[1]
for d in ['radical_norm','radical_phase','radical_linear','radical_newton','official/kickmix']:
    sys.path.insert(0,str(ROOT/d))
import kickmix as km
import phase_flags_generic,phase_address_park,lookup_flag_park,phase_lword_park
import curvature_generic,phase_lword_delay,parked_input_allocator
import address_helpers

def build(source,address_certificate,curvature_certificate,phase_certificate,late_certificate=None,direct_curvature=None,checkpoint=None,lookup_one=True,evict_cache=False):
    lines=source.splitlines();report={}
    lines,report['phase_flags']=phase_flags_generic.transform(lines)
    lines,report['phase_address']=phase_address_park.transform(lines,True)
    lines,report['lookup_bridge']=lookup_flag_park.transform(lines,one=lookup_one)
    lines,report['phase_lword']=phase_lword_park.transform(lines,tuple(phase_certificate['parked_lowword_indices']),
                    phase_certificate['decoder'],phase_certificate.get('omit_lookup',False))
    if evict_cache:
        import phase_cache_evict
        lines,report['cache_eviction']=phase_cache_evict.transform(lines)
    lines,report['curvature']=curvature_generic.transform(lines,curvature_certificate,direct_curvature)
    lines,report['address']=address_helpers.transform(lines,address_certificate)
    if checkpoint is not None:
        Path(checkpoint).write_text('\n'.join(lines)+'\n')
        Path(str(checkpoint)+'.json').write_text(json.dumps(report,indent=2)+'\n')
    if late_certificate is None:
        late_certificate,report['late_fit']=phase_lword_delay.fit(lines,phase_certificate['decoder'],exclude=range(14,22))
    else:
        late_certificate=json.loads(json.dumps(late_certificate.get('decoder',late_certificate)))
        high=set()
        for r in late_certificate['relations']:
            high.update(q for q in r['linear'] if q>=76)
            for a,b in r['products']:high.update(q for q in a+b if q>=76)
        assert len(high)<=1,high
        top=report['address']['hoisted_top_wire']
        if high and top is not None:
            old=next(iter(high));new=top
            for r in late_certificate['relations']:
                r['linear']=[new if q==old else q for q in r['linear']]
                r['products']=[[[new if q==old else q for q in side] for side in product] for product in r['products']]
            report['late_control_relabel']={str(old):new}
    lines,report['late_lword']=phase_lword_delay.transform(lines,phase_certificate['decoder'],late_certificate)
    logical=lines[:]
    lines,report['allocation']=parked_input_allocator.recolor(lines)
    return lines,logical,report,late_certificate

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output')
    ap.add_argument('--address',required=True);ap.add_argument('--curvature',required=True);ap.add_argument('--phase',required=True);ap.add_argument('--late');ap.add_argument('--direct')
    ap.add_argument('--two-flags',action='store_true');ap.add_argument('--evict-cache',action='store_true')
    args=ap.parse_args();read=lambda p:json.loads(Path(p).read_text())
    source=str(km.Circuit.from_file(args.input))
    lines,logical,report,late=build(source,read(args.address),read(args.curvature),read(args.phase),read(args.late) if args.late else None,read(args.direct) if args.direct else None,Path(args.output).with_suffix('.before_late.kmx'),not args.two_flags,args.evict_cache)
    p=Path(args.output);p.parent.mkdir(parents=True,exist_ok=True)
    p.with_suffix('.logical.kmx').write_text('\n'.join(logical)+'\n');p.with_suffix('.kmx').write_text('\n'.join(lines)+'\n')
    p.with_suffix('.late.json').write_text(json.dumps(late,indent=2)+'\n')
    c=km.Circuit('\n'.join(lines)+'\n');c.to_file(str(p),format='kmb')
    report['summary']=dict(Q=c.num_qubits,static_toffolis=c.operation_statistics().num_toffoli_like,
        fine_rotations=c.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4),T=c.operation_statistics().num_t_like,
        source_sha256=hashlib.sha256(source.encode()).hexdigest(),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
    p.with_suffix('.build.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report['summary'],indent=2),flush=True)
