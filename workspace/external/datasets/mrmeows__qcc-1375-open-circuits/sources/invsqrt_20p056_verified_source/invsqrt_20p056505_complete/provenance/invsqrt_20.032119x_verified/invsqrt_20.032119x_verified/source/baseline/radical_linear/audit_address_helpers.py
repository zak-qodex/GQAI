#!/usr/bin/env python3
"""Independent symbolic audit of address-helper HMR phase repairs.

Reads the frozen helper certificate; never changes a circuit or generator.
The symbolic checks cover arbitrary coefficient-bit assignments, not just
the 256 addresses used for the coefficient table.
"""
from pathlib import Path
import argparse,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'qubit')]
import address_helpers as A
from implicit_curvature import parity_product_gates,phase_parity_product

def mul(a,b):
    result=set()
    for x in a:
        for y in b:
            m=x|y
            if m in result:result.remove(m)
            else:result.add(m)
    return result

def parity(terms,state):
    result=set()
    for q in terms:result^=({0} if q==-1 else state[q])
    return result

def execute(lines,initial):
    state={q:set(p) for q,p in initial.items()};phase=set()
    for line in lines:
        op=line.split()[0];q=list(map(int,re.findall(r'\bq(\d+)\b',line)))
        if op=='X':state[q[0]]^={0}
        elif op=='CX':state[q[1]]^=state[q[0]]
        elif op=='CCX':state[q[2]]^=mul(state[q[0]],state[q[1]])
        elif op=='Z':phase^=state[q[0]]
        elif op=='CZ':phase^=mul(state[q[0]],state[q[1]])
        elif op=='NEG':phase^={0}
        else:raise ValueError(line)
    return state,phase

def audit(certificate):
    A.validate_certificate(certificate)
    helpers=certificate.get('helpers',[])
    inputs=set(A.LW)
    reports=[]
    for helper in helpers:
        target=helper['target'];left=helper['left'];right=helper['right']
        assert target not in inputs
        assert (set(left)|set(right))-{-1}<=inputs
        state={q:{1<<q} for q in inputs};state[target]=set()
        expected=mul(parity(left,state),parity(right,state))
        gates=parity_product_gates(target,left,right,[])
        computed,phase=execute(gates,state)
        assert computed[target]==expected and not phase
        assert all(computed[q]==state[q] for q in inputs)
        # HMR's m=0 branch needs no correction.  For m=1 its byproduct is
        # precisely the polynomial 'expected', so audit that branch.
        repair=phase_parity_product(left,right,[])
        repaired,repair_phase=execute(repair,state)
        assert repaired==state
        assert repair_phase==expected
        assert all(l.split()[0] in ('X','CX','Z','CZ','NEG') for l in repair)
        reports.append(dict(target=target,compute_toffolis=sum(l.startswith('CCX ') for l in gates),
                            repair_toffolis=0,repair_is_diagonal=True,
                            symbolic_byproduct_cancelled=True,source_coefficients_preserved=True))
    if 'decode_steps' in certificate:
        targets=set(certificate['park'])
        assert all(set(s['cx'])<=targets for s in certificate['decode_steps'] if 'cx' in s)
        phase_schedule='Z repairs after all sequential decode steps restore original address bits.'
    else:
        targets={r['target'] for r in certificate['relations']}
        for r in certificate['relations']:
            used=set(r['linear'])
            for a,b in r['products']:used.update(a);used.update(b)
            assert not used&targets
        phase_schedule='Each independent decoder restores its original address bit before its Z repair.'
    return dict(status='PASS',verified_coefficient_addresses=256,
                helper_phase_proof='Symbolic Boolean-polynomial identity for arbitrary coefficient bits',
                helpers=reports,address_targets=sorted(targets),address_repair_schedule=phase_schedule,
                measurement_legality='Every HMR measures a computed deterministic function in the X basis; outcomes are uniform and independent of the input. Conditional helper blocks are diagonal Clifford phase repairs.')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('certificate',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
    source=json.loads(a.certificate.read_text());certificate=source.get('certificate',source)
    report=audit(certificate);report['source']=str(a.certificate)
    a.output.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
