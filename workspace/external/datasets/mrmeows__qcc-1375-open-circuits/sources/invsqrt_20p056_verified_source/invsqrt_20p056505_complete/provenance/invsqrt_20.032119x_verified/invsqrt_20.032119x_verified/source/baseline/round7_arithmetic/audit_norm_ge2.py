#!/usr/bin/env python3
"""Audit retaining the normalization ladder's existing G=[e>=2] bit.

This is a component certificate for the balanced-normalization emitter. It
does not modify an accepted submission or emit a new submission circuit.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round7_arithmetic','round6_root']]
import address_inplace_physical as A
P=A.P


def phase_run(lines,nq):
    xs=np.arange(1,P.N+1,dtype=np.uint32)
    q=A.initial(lines,xs)+[0]*max(0,nq-(1+max(A.B.qs('\n'.join(lines)))))
    bits={};phase={};serial=0
    def add(symbols,value):
        for s in symbols:phase[s]=phase.get(s,0)^value
    for i,line in enumerate(lines):
        p=line.split();op=p[0];w=P.qs(line);b=list(map(int,P.BRE.findall(line)))
        if op=='HMR':
            assert ' if 'not in line
            serial+=1;bits[b[0]]={serial};add({serial},q[w[0]])
            P.basis_step(q,line)
        elif op in ['Z','CZ','CCZ','NEG']:
            value=P.MASK
            for wire in w:value&=q[wire]
            add(bits[b[0]]if b else{0},value)
        else:
            assert ' if 'not in line and op not in ['PUSH_CONDITION','POP_CONDITION','Z_POW'],(i,line)
            P.basis_step(q,line)
    return q,{s:v for s,v in phase.items()if v},serial


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'round7_root/overlap63_joint16_clean.kmx')
    ap.add_argument('--output',type=Path,default=ROOT/'round7_arithmetic/norm_ge2.proof.json')
    a=ap.parse_args();text=a.input.read_text();lines=text.splitlines()
    assert lines[47]=='CCX q23 q18 q24'
    assert lines[140:142]==['HMR q24 b0','CZ q23 q18 if b0']
    assert lines[142]=='HMR q23 b0'
    assert lines[166].startswith('CSWAP ')
    assert lines[230:234]==['X q21','CX q45 q21','HMR q45 b317','Z q21 if b317']
    uses=[(i,l)for i,l in enumerate(lines)if i>140 and re.search(r'\bq24\b',l)]
    assert uses[0]==(270,'CCX q16 q14 q24')
    xs=np.arange(1,P.N+1,dtype=np.uint32)
    exponent=((22-np.frexp(xs)[1])//2).astype(np.uint32)
    desired=int.from_bytes(np.packbits((exponent>=2).astype(np.uint8),bitorder='little').tobytes(),'little')
    produced=A.full_at(lines,48)
    assert produced[24]==desired
    prefix=lines[:234];old,oldphase,oldm=phase_run(prefix,47);assert not oldphase
    kept=prefix[:140]+prefix[142:]
    state,phase,measurements=phase_run(kept,47);assert not phase
    assert state[24]==desired
    assert all(a==b for i,(a,b)in enumerate(zip(old,state))if i!=24)
    flags={}
    for j,q in enumerate([41,42,43,44]):
        v=int.from_bytes(np.packbits(((exponent>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
        flags[str(q)]=state[q]==v;assert flags[str(q)]
    g=state[42]^state[43]^state[44]^(state[42]&state[43])^(state[42]&state[44])
    assert g==desired
    bit=1+max(map(int,P.BRE.findall(text)))
    erase=[f'HMR q24 b{bit}',f'Z q42 if b{bit}',f'Z q43 if b{bit}',
        f'Z q44 if b{bit}',f'CZ q42 q43 if b{bit}',f'CZ q42 q44 if b{bit}']
    returned,repairs,measurements2=phase_run(kept+erase,47)
    assert returned==old and not repairs
    marker='CCX q41 q24 q2'
    marked,markerphase,_=phase_run(kept+[marker]+erase,47)
    expected=old.copy();expected[2]^=old[41]&desired
    assert marked==expected and not markerphase
    report=dict(status='EXACT_FULL_DOMAIN_COMPONENT_PASS',legal_inputs=P.N,
        source=str(a.input.relative_to(ROOT)),source_sha256=hashlib.sha256(text.encode()).hexdigest(),
        exponent='floor((22-bit_length(x))/2)',G='e>=2, equivalently x<2^18',
        G_wire=24,production_instruction=47,production_gate=lines[47],
        old_HMR_and_repair=[dict(instruction=i,gate=lines[i])for i in [140,141]],
        old_measurement_bit_dead_before_next_unconditional_overwrite=True,
        next_b0_write=dict(instruction=142,gate=lines[142]),
        unchanged_normalization_interval=[146,234],first_CSWAP=166,
        no_q24_operand_use_after_old_HMR_before_lookup=True,
        next_q24_use=dict(instruction=uses[0][0],gate=uses[0][1]),
        retained_q24_matches_G_on_full_domain=True,
        every_other_wire_equals_original_after_normalization=True,
        clean_exponent_flags_after_instruction233=flags,
        exact_G_repair='q42 XOR q43 XOR q44 XOR(q42 AND q43) XOR(q42 AND q44)',
        new_HMR_and_zero_Toffoli_repair=erase,
        all_independent_HMR_phase_coefficients_zero=True,
        retained_then_erased_component_all_endpoints_equal=True,
        marker_gate=marker,marker_component_all_endpoints_and_phases_match=True,
        extra_G_construction_toffolis=0,extra_G_repair_toffolis=0,
        G_erased_before_lookup=True,
        conflict_note='Retained F=q22 also requires replacing old compression at243; G=q24 itself is unused until270.')
    a.output.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':main()
