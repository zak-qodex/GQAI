#!/usr/bin/env python3
"""Bounded exact rank refinement of the L6 late q26/q27 coefficient decoders.

The fixed coefficients, logical coordinate frame and every phase instruction
are preserved.  A supplied certificate makes regeneration deterministic.
"""
from pathlib import Path
import argparse,hashlib,json,sys

ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round6_arithmetic','round5_phase','radical_phase']]
import refine_adaptive_decoders as R
import l6_exact as L
from address_probe import states_at,N

OLD=ROOT/'round5_phase/l6_exact.certificate.json'
PROBE=ROOT/'round5_arithmetic/late_lword_probe.json'

def run_pure(entry,lines):
    state=entry[:];full=(1<<N)-1
    for line in lines:
        op=line.split()[0];q=L.qs(line)
        assert ' if ' not in line
        if op=='X':state[q[0]]^=full
        elif op=='CX':state[q[1]]^=state[q[0]]
        elif op=='CCX':state[q[2]]^=state[q[0]]&state[q[1]]
        else:raise AssertionError(line)
    return state

def refine(seconds):
    old=json.loads(OLD.read_text())['late_extensions']
    checkpoint=next(c for c in json.loads(PROBE.read_text())['checkpoints']if c['checkpoint']==11917)
    values={int(q):int(v,16)for q,v in checkpoint['tables'].items()}
    relations=[]
    for relation in old:
        target=relation['target']
        cert=dict(name=f'L6_late_q{target}',variables=relation['variables'],targets=[target],
                  joint_products=[dict(left=u,right=v,targets=[target])for u,v in relation['products']],
                  affine=[dict(target=target,linear=[q for q in relation['linear']if q!=-1],constant=-1 in relation['linear'])],
                  toffolis=relation['toffolis'])
        new=R.refine(values,cert,seconds)
        affine=new['affine'][0]
        refined=dict(target=target,products=[[p['left'],p['right']]for p in new['joint_products']],
                     linear=([-1]if affine['constant']else[])+affine['linear'],
                     toffolis=new['toffolis'],variables=new['variables'],
                     rank_refinement=new.get('rank_refinement'),verified_addresses=256)
        assert L.relation_value(refined,values,L.MASK)==values[target]
        relations.append(refined)
    return dict(original_certificate_sha256=hashlib.sha256(OLD.read_bytes()).hexdigest(),
                table_probe_sha256=hashlib.sha256(PROBE.read_bytes()).hexdigest(),relations=relations,
                old_toffolis=sum(r['toffolis']for r in old),new_toffolis=sum(r['toffolis']for r in relations))

def transform(lines,certificate):
    assert hashlib.sha256(OLD.read_bytes()).hexdigest()==certificate['original_certificate_sha256']
    old=json.loads(OLD.read_text())['late_extensions']
    replacements={};records=[]
    for original,replacement in zip(old,certificate['relations']):
        assert original['target']==replacement['target']
        needle=L.gates(original)
        matches=[i for i in range(len(lines)-len(needle)+1)if lines[i:i+len(needle)]==needle]
        assert len(matches)==1,(original['target'],matches)
        start=matches[0];stop=start+len(needle);new=L.gates(replacement)
        entry=states_at(lines,start)
        assert L.relation_value(original,entry,(1<<N)-1)==L.relation_value(replacement,entry,(1<<N)-1)
        assert run_pure(entry,needle)==run_pure(entry,new)
        replacements[start]=(stop,new)
        records.append(dict(target=original['target'],start=start,stop=stop,
                            old_toffolis=original['toffolis'],new_toffolis=replacement['toffolis'],
                            exact_full_domain_inputs=N,all_wire_gate_simulation_equal=True,
                            no_measurements=True,no_new_qubits=True))
    result=[];i=0
    while i<len(lines):
        if i in replacements:i,new=replacements[i];result+=new
        else:result.append(lines[i]);i+=1
    assert [l for l in result if l.startswith('Z_POW ')]==[l for l in lines if l.startswith('Z_POW ')]
    # Both replacement blocks restore every parity workspace exactly.  The
    # exact product identities above therefore imply their complete basis
    # equality, with no measurement symbols or phase contributions.
    return result,dict(status='EXACT_FULL_DOMAIN_PASS',records=records,
                       source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
                       output_sha256=hashlib.sha256(('\n'.join(result)+'\n').encode()).hexdigest(),
                       old_toffolis=certificate['old_toffolis'],new_toffolis=certificate['new_toffolis'],
                       numerical_angles_unchanged=True,no_new_measurements=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'round6_arithmetic/l6_regroup5_f0.logical.kmx')
    ap.add_argument('--output',type=Path,default=ROOT/'round6_arithmetic/l6_regroup5_f0_refined')
    ap.add_argument('--certificate',type=Path);ap.add_argument('--seconds',type=float,default=12)
    a=ap.parse_args();cert=json.loads(a.certificate.read_text())if a.certificate else refine(a.seconds)
    a.output.with_suffix('.certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
    lines,proof=transform(a.input.read_text().splitlines(),cert)
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(lines)+'\n')
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print('RESULT',json.dumps(proof),flush=True)

if __name__=='__main__':main()
