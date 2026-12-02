#!/usr/bin/env python3
"""Retire two bootstrap helpers before the final two address outputs.

The shared51T decoder is replaced by a staged60T decoder. Each helper is
randomly measured with its original phase correction before the next output
is decoded; all independent phase coefficients and output wires are checked.
"""
from pathlib import Path
import argparse, hashlib, json, sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_arithmetic'))
import stage_address as S


def subset(cert, targets):
    return dict(cert,joint_products=[dict(p,targets=[t for t in p['targets']if t not in targets])
                                    for p in cert['joint_products']if any(t not in targets for t in p['targets'])],
                decode_steps=[s for s in cert['decode_steps']if'relation'not in s or s['relation']['target']not in targets])


def make(seconds=4):
    cert,mapping,values=S.context();targets=[16,17];helpers=[78,79]
    remaining=targets[:];retired=[];stages=[]
    first=subset(cert,targets)
    for target,helper in zip(targets,helpers):
        retired.append(helper)
        rel=S.L.exact_quadratic(values,target,values[target],remaining+retired)
        form=dict(name=f'address_multi_{target}_retire_{helper}',variables=rel['variables'],targets=[target],
                  joint_products=[dict(left=u,right=v,targets=[target])for u,v in rel['products']],
                  affine=[dict(target=target,linear=[q for q in rel['linear']if q!=-1],constant=-1 in rel['linear'])],toffolis=rel['toffolis'])
        refined=S.R.refine(values,form,seconds)
        stages.append(dict(target=target,helper=helper,decoder=refined))
        remaining.remove(target)
    return dict(postponed_targets=targets,retired_helpers=helpers,stages=stages,
                first_products=len(first['joint_products']),old_toffolis=51,
                new_toffolis=3+len(first['joint_products'])+sum(s['decoder']['toffolis']for s in stages))


def transform(lines,selected):
    cert,mapping,_=S.context()
    frame=[f'CX q{s["cx"][0]} q{s["cx"][1]}'for s in cert['decode_steps']if'cx'in s]
    repairs=[f'Z q{q} if b{331+q-14}'for q in range(14,22)]
    helpers=list(reversed(cert['helpers']))
    original=S.physical_products(cert,mapping)+frame+repairs+sum((S.helper_erase(h,mapping)for h in helpers),[])
    found=[i for i in range(len(lines)-len(original)+1)if lines[i:i+len(original)]==original]
    assert len(found)==1,found
    start=found[0];stop=start+len(original)
    new=S.physical_products(subset(cert,selected['postponed_targets']),mapping)
    for stage in selected['stages']:
        h=next(h for h in helpers if mapping[h['target']]==stage['helper'])
        new+=S.helper_erase(h,mapping)+S.J.gates(stage['decoder'])
    new+=frame+repairs+sum((S.helper_erase(h,mapping)for h in helpers if mapping[h['target']]not in selected['retired_helpers']),[])
    entry=S.E.states_at(lines,start)
    oldstate,oldphase=S.run_phase(entry,original);newstate,newphase=S.run_phase(entry,new)
    assert oldstate==newstate and oldphase==newphase
    out=lines[:start]+new+lines[stop:]
    return out,dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=S.E.N,start=start,stop=stop,
                    old_toffolis=51,new_toffolis=selected['new_toffolis'],
                    postponed_targets=selected['postponed_targets'],retired_helpers=selected['retired_helpers'],
                    all_wire_gate_identity=True,all_independent_measurement_phase_coefficients_equal=True,
                    source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
                    output_sha256=hashlib.sha256(('\n'.join(out)+'\n').encode()).hexdigest())


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'build/joint.logical.kmx')
    ap.add_argument('--output',type=Path,default=ROOT/'round7_arithmetic/staged_address60')
    ap.add_argument('--certificate',type=Path);ap.add_argument('--seconds',type=float,default=4)
    a=ap.parse_args();cert=json.loads(a.certificate.read_text())if a.certificate else make(a.seconds)
    a.output.with_suffix('.certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
    out,proof=transform(a.input.read_text().splitlines(),cert)
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(out)+'\n')
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print('RESULT',json.dumps(proof),flush=True)


if __name__=='__main__':main()
