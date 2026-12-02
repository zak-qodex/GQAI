#!/usr/bin/env python3
"""Decode both late L6 coefficients with shared quadratic products."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/'round6_arithmetic')]
import refine_l6_extensions as E
R,L=E.R,E.L

def gates(cert):
    out=[]
    for p in cert['joint_products']:
        anchor,*others=p['targets']
        fan=[f'CX q{anchor} q{q}'for q in others]
        out+=fan+L.parity_product_gates(anchor,p['left'],p['right'],[])+fan
    for p in cert['affine']:
        if p['constant']:out.append(f'X q{p["target"]}')
        out += [f'CX q{q} q{p["target"]}'for q in p['linear']]
    return out

def make(seconds):
    checkpoint=next(c for c in json.loads(E.PROBE.read_text())['checkpoints']if c['checkpoint']==11917)
    values={int(q):int(v,16)for q,v in checkpoint['tables'].items()}
    forms=[L.exact_quadratic(values,t,values[t],L.TARGETS)for t in (26,27)]
    assert forms[0]['variables']==forms[1]['variables']
    cert=dict(name='L6_late_joint26_27',variables=forms[0]['variables'],targets=[26,27],
              joint_products=[dict(left=u,right=v,targets=[r['target']])for r in forms for u,v in r['products']],
              affine=[dict(target=r['target'],linear=[q for q in r['linear']if q!=-1],constant=-1 in r['linear'])for r in forms],
              toffolis=sum(r['toffolis']for r in forms))
    result=R.refine(values,cert,seconds)
    result.update(original_certificate_sha256=hashlib.sha256(E.OLD.read_bytes()).hexdigest(),
                  table_probe_sha256=hashlib.sha256(E.PROBE.read_bytes()).hexdigest(),old_toffolis=22)
    return result

def transform(lines,cert):
    assert hashlib.sha256(E.OLD.read_bytes()).hexdigest()==cert['original_certificate_sha256']
    original=json.loads(E.OLD.read_text())['late_extensions']
    needle=sum((L.gates(r)for r in original),[])
    matches=[i for i in range(len(lines)-len(needle)+1)if lines[i:i+len(needle)]==needle]
    assert len(matches)==1,matches
    start=matches[0];stop=start+len(needle);new=gates(cert)
    entry=E.states_at(lines,start)
    assert E.run_pure(entry,needle)==E.run_pure(entry,new)
    result=lines[:start]+new+lines[stop:]
    return result,dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=E.N,
                       all_wire_gate_simulation_equal=True,no_new_qubits=True,no_new_measurements=True,
                       old_toffolis=22,new_toffolis=cert['toffolis'],start=start,stop=stop,
                       source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
                       output_sha256=hashlib.sha256(('\n'.join(result)+'\n').encode()).hexdigest())

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'round6_arithmetic/l6_regroup5_f0.logical.kmx')
    ap.add_argument('--output',type=Path,default=ROOT/'round6_arithmetic/l6_regroup5_f0_joint')
    ap.add_argument('--seconds',type=float,default=12);ap.add_argument('--certificate',type=Path)
    a=ap.parse_args();cert=json.loads(a.certificate.read_text())if a.certificate else make(a.seconds)
    a.output.with_suffix('.certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
    lines,proof=transform(a.input.read_text().splitlines(),cert)
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(lines)+'\n')
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print('RESULT',json.dumps(proof),flush=True)

if __name__=='__main__':main()
