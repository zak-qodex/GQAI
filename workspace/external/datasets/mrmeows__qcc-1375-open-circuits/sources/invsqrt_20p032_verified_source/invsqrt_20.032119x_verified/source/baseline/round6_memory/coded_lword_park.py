#!/usr/bin/env python3
"""Park one coded L-word degree of freedom through curvature and inner work."""
from pathlib import Path
import argparse,hashlib,json,re,sys,time
import numpy as np
import pool_lookup as L
ROOT=L.ROOT;B=L.B;N=3133452;MASK=(1<<N)-1

def gates(relation,target=None):
    target=relation['target']if target is None else target;out=[]
    for left,right in relation['products']:out+=L.D.parity_product_gates(target,left,right,[])
    if relation['constant']:out.append(f'X q{target}')
    out +=[f'CX q{q} q{target}'for q in relation['linear']]
    return out

def run(q,lines):
    q=q[:];stack=[]
    for line in lines:
        p=line.split();op=p[0];w=B.qs(line)
        if op=='X':q[w[0]]^=MASK
        elif op=='CX':q[w[1]]^=q[w[0]]
        elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
        elif op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        elif op=='CSWAP':
            c,a,b=w;d=q[c]&(q[a]^q[b]);q[a]^=d;q[b]^=d
        elif op in ('R','HMR'):q[w[0]]=0
        elif op=='PUSH_CONDITION':stack.append(q[:])
        elif op=='POP_CONDITION':assert stack.pop()==q
    assert not stack
    return q

def checkpoints(lines,points):
    xs=np.arange(1,N+1,dtype=np.uint32);q=[0]*(1+max(B.qs('\n'.join(lines))));result={};previous=0
    for j in range(22):q[j]=int.from_bytes(np.packbits(((xs>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
    for point in sorted(points):q=run(q,lines[previous:point]);result[point]=q;previous=point
    return result

def transform(lines,certificate,verify=True):
    digest=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest();assert digest==certificate['source_sha256']
    start,stop,late=certificate['start'],certificate['stop'],certificate['late'];direction=certificate['direction'];target=direction[0]
    assert not any(set(direction)&set(B.qs(s))for s in lines[stop:late])
    assert set(s.split()[0]for s in lines[start:stop])<={'X','CX','CCX','R'}
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    encode=[f'CX q{target} q{q}'for q in direction[1:]]
    front=[s for relation in certificate['front_relations']for s in gates(relation)]
    prefix=encode+[f'HMR q{target} b{bit}']+front
    restore=gates(certificate['late_relation'],target)+encode+[f'Z q{target} if b{bit}']
    result=lines[:start]+prefix+lines[stop:late]+restore+lines[late:]
    report=dict(source_sha256=digest,direction=direction,start=start,stop=stop,late=late,new_measurement=bit,
                old_front_toffolis=sum(s.startswith('CCX ')for s in lines[start:stop]),new_front_toffolis=sum(s.startswith('CCX ')for s in front),late_toffolis=sum(s.startswith('CCX ')for s in restore),
                no_intervening_direction_wire_uses=True,no_added_quantum_wire=True,measurement_fixup='Only the fresh random X-measurement result controls Z on the exactly restored original coefficient bit.')
    if verify:
        states=checkpoints(lines,[start,stop,late]);parent=states[start][target]
        expected=states[stop][:]
        for q in direction[1:]:expected[q]^=expected[target]
        expected[target]=0
        assert run(states[start],prefix)==expected
        encoded=states[late][:]
        for q in direction[1:]:encoded[q]^=encoded[target]
        encoded[target]=0
        restored=run(encoded,restore);assert restored==states[late]
        assert parent==restored[target]
        report.update(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=N,all_front_endpoint_wires_equal=True,all_post_restore_wires_equal=True,added_HMR_phase_coefficient_zero=True)
    report['extra_toffolis']=report['new_front_toffolis']-report['old_front_toffolis']+report['late_toffolis']
    assert [s for s in result if s.startswith('Z_POW ')]==[s for s in lines if s.startswith('Z_POW ')]
    return result,report

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=ROOT/'round6_arithmetic/l6_regroup5_f0_joint.logical.kmx');ap.add_argument('--certificate',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    lines,report=transform(a.input.read_text().splitlines(),json.loads(a.certificate.read_text()))
    text='\n'.join(lines)+'\n';a.output.parent.mkdir(parents=True,exist_ok=True);a.output.with_suffix('.logical.kmx').write_text(text)
    report['output_sha256']=hashlib.sha256(text.encode()).hexdigest();a.output.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__':main()
