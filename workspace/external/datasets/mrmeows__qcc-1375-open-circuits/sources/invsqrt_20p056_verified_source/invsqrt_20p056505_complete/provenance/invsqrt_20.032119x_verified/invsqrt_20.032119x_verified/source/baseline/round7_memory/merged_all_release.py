#!/usr/bin/env python3
"""Deterministic minimal-dependency reproduction of the 63-qubit late cut."""
from pathlib import Path
import argparse,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_memory'))
import share_l8_late as S
import share_l9_late as G
C,I,B,L=S.C,S.I,S.B,S.L


def renamed(lines,mapping):
    return[re.sub(r'\bq(\d+)\b',lambda m:f'q{mapping[int(m[1])]}',s)for s in lines]


def joint_gates(cert):
    out=[]
    for p in cert['joint_products']:
        t,*rest=p['targets'];fan=[f'CX q{t} q{q}'for q in rest]
        out+=fan+L.D.parity_product_gates(t,p['left'],p['right'],[])+fan
    for a in cert['affine']:
        if a['constant']:out.append(f'X q{a["target"]}')
        out += [f'CX q{q} q{a["target"]}'for q in a['linear']]
    return out


def l4_gates(cert):
    out=[]
    for p in cert['products']:
        t,*rest=p['targets'];fan=[f'CX q{t} q{q}'for q in rest]
        out+=fan+L.D.parity_product_gates(t,p['left'],p['right'],[])+fan
    for a in cert['linear']:
        out += [f'X q{a["target"]}'if q==-1 else f'CX q{q} q{a["target"]}'for q in a['controls']]
    return out+cert['unmix']


def cleanup(cert,bit):
    old=cert['old_coded_certificate']['original_component']['late']
    assert(old['first_mask'],old['second_mask'])==(2,1)
    out=[f'HMR q1000 b{bit}']
    for line in L.D.phase_parity_product(old['helper']['left'],old['helper']['right'],[]):
        out.append(line+f' if b{bit}'if line.split()[0]in('CZ','Z','NEG')else line)
    out+=['CX q46 q61','CX q61 q46','CX q46 q61','CX q46 q62','CX q46 q25']
    return out


def reverse_match(lines,stop,pattern):
    cursor=stop;missing=[]
    for i in reversed(range(len(pattern))):
        line=pattern[i]
        if cursor and lines[cursor-1]==line:cursor-=1
        else:
            assert line.startswith(('CX ','R ')),(i,line,cursor,lines[cursor-1]);missing.append(i)
    return cursor,sorted(missing)


def forward_match(lines,start,pattern):
    cursor=start;missing=[]
    for i,line in enumerate(pattern):
        while lines[cursor].startswith('R '):cursor+=1
        if lines[cursor]==line:cursor+=1
        else:
            assert line.startswith(('CX ','R ')),(i,line,cursor,lines[cursor]);missing.append(i)
    return cursor,missing


def transform(lines,cert,layout):
    mapping={int(q):v for q,v in layout['coded_mapping'].items()}
    helper=mapping[1000];bit=layout['helper_bit']
    hits=[i for i,s in enumerate(lines)if s==f'HMR q{helper} b{bit}'];assert len(hits)==1
    body_stop=hits[0];coded=renamed(S.emit(cert['old_coded_certificate']),mapping)
    start,coded_missing=reverse_match(lines,body_stop,coded)
    middle=renamed(cleanup(cert,bit),mapping)
    assert lines[body_stop:body_stop+len(middle)]==middle
    mapping.update({int(q):v for q,v in layout['joint_targets'].items()})
    joint=renamed(joint_gates(cert['old_joint_certificate']),mapping)
    jstop,joint_missing=forward_match(lines,body_stop+len(middle),joint)
    mapping.update({int(q):v for q,v in layout['L4_targets'].items()})
    last=renamed(l4_gates(cert['old_L4_certificate']),mapping)
    stop,last_missing=forward_match(lines,jstop,last)
    states=C.checkpoints(lines,[start,stop]);q=states[start][:]
    for pattern,missing in((coded,coded_missing),(middle,[]),(joint,joint_missing),(last,last_missing)):
        if pattern is middle:
            q,events=I.lookup_run(pattern,q,C.MASK);assert events==1
        else:
            for i,line in enumerate(pattern):
                if i in missing:assert line.startswith('CX ')and q[B.qs(line)[0]]==0,line
                q=C.run(q,[line])
    assert q==states[stop]
    touched=set(B.qs('\n'.join(lines[start:stop])))
    spare=next(q for q in range(len(states[start]))if q not in touched and states[start][q]==states[stop][q]==0)
    newmap=dict(mapping);newmap[1000]=spare
    new=[f'SWAP q{helper} q{spare}']+renamed(G.emit(cert),newmap)+renamed(cleanup(cert,bit),newmap)+renamed(cert['new_L4_unmix'],newmap)
    actual,ne=I.lookup_run(new,states[start],C.MASK);old,oe=I.lookup_run(lines[start:stop],states[start],C.MASK)
    assert actual==old==states[stop]and ne==oe==1
    result=lines[:start]+new+lines[stop:]
    assert[s for s in result if s.startswith('Z_POW ')]==[s for s in lines if s.startswith('Z_POW ')]
    old_t=sum(s.startswith('CCX ')for s in lines[start:stop]);new_t=sum(s.startswith('CCX ')for s in new)
    assert old_t-new_t==58-cert['total_late_toffolis']
    return result,dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=C.N,all_endpoint_wires_equal=True,
                       independent_helper_measurement_phase_coefficients_zero=True,
                       old_random_helper_measurements=oe,new_random_helper_measurements=ne,
                       existing_clean_spare=spare,old_helper_slot=helper,no_new_qubits=True,no_new_measurements=True,
                       unchanged_fine_angles=True,no_physical_recoloring=True,start=start,stop=stop,new_stop=start+len(new),
                       old_toffolis=old_t,new_toffolis=new_t,saved_unconditional_toffolis=old_t-new_t,
                       coded_missing=coded_missing,joint_missing=joint_missing,L4_missing=last_missing,mapping=newmap)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'round7_root/phaseclean63.kmx')
    ap.add_argument('--certificate',type=Path,default=ROOT/'round7_memory/l8_helper_l4_warm.certificate.json')
    ap.add_argument('--layout',type=Path,default=ROOT/'round7_memory/l8_helper_l4.layout.json')
    ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();raw=a.input.read_text();lines,proof=transform(raw.splitlines(),json.loads(a.certificate.read_text()),json.loads(a.layout.read_text()))
    text='\n'.join(lines)+'\n';c=L.km.Circuit(text);stats=c.operation_statistics()
    a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    proof.update(Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),
                 source_sha256=hashlib.sha256(raw.encode()).hexdigest(),output_sha256=hashlib.sha256(text.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print('RESULT',json.dumps(proof),flush=True)


if __name__=='__main__':main()
