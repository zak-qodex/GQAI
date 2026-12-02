"""Retain paid-for prefix tests for the final normalization phase decoder.

P4 is retained from its original wire. P8 and P16 are copied from the two
remaining normalization flags only after the first three independent random
X-basis outcomes show that their parent prefixes will be evaluated. Every
cache is erased by HMR and a Clifford phase fixup. Physical cache slots are
fixed, because their lifetimes cross mutually exclusive classical branches;
a linear lifetime allocator must not recolor this completed circuit.
"""
from pathlib import Path
import sys,os,json,hashlib,re,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
B=ROOT/'source/baseline'
os.chdir(B);sys.path[:0]=[str(B/'round7_arithmetic'),str(B/'round6_root'),str(ROOT/'compiler')]
import address_inplace_physical as I
from exact_phase_ledger import ZERO,ONE,pmul
P=I.P

def branch_ledger(entry,lines,norm_outcomes):
    """Fix five random norm outcomes, retain every other outcome symbolically."""
    q=entry.copy();bits={};counts={};phase={};active=ONE;stack=[];toffoli=0
    def bit(b):
        if b not in bits:bits[b]=frozenset([frozenset([b+':external'])])
        return bits[b]
    def add(poly,value):
        for monomial in poly:phase[monomial]=phase.get(monomial,0)^value
    for line in lines:
        z=line.split();op=z[0];w=I.B.qs(line)
        if op=='PUSH_CONDITION':stack.append(active);active=pmul(active,bit(z[-1]));continue
        if op=='POP_CONDITION':active=stack.pop();continue
        cond=pmul(active,bit(z[-1]))if' if 'in line else active
        if op=='HMR':
            assert cond in (ZERO,ONE),('random-dependent measurement schedule',line)
            if cond==ZERO:continue
            b=z[2];serial=counts.get(b,0);counts[b]=serial+1
            outcome=(ONE if norm_outcomes[b]else ZERO)if b in norm_outcomes else frozenset([frozenset([f'{b}:{serial}'])])
            bits[b]=outcome;add(outcome,q[w[0]]);q[w[0]]=0
        elif op in ['NEG','Z','CZ','CCZ']:
            v=P.MASK
            for j in w:v&=q[j]
            add(cond,v)
            if op=='CCZ':assert cond in (ZERO,ONE);toffoli+=cond==ONE
        elif op=='BIT_INVERT':bits[z[1]]=bit(z[1])^cond
        elif op in ['BIT_STORE0','BIT_STORE1']:
            old=bit(z[1]);value=ZERO if op=='BIT_STORE0'else ONE
            bits[z[1]]=old^pmul(cond,old^value)
        elif op in ['X','CX','CCX','CSWAP','SWAP','R']:
            assert cond in (ZERO,ONE),('random-helper-dependent basis action',line)
            if cond==ONE:
                if op in ['CCX','CSWAP']:toffoli+=1
                P.basis_step(q,line.split(' if ')[0])
    assert not stack
    return q,{m:v for m,v in phase.items()if v},toffoli

def main():
    tic=time.monotonic();src=ROOT/'compiler/partial3_cached_pass12.kmx';L=src.read_text().splitlines()
    start,stop=41437,42037
    assert L[start]=='X q0'and L[41441]=='HMR q23 b0'and L[41520]=='HMR q17 b318'and L[stop].startswith('SWAP ')
    cache4,cache8,cache16=32,33,34
    assert all(not any(w in I.B.qs(l)for l in L[start:stop])for w in [cache4,cache8,cache16])
    fresh=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
    choose,b4,b8,b16,cleanup4,cleanup3=range(fresh,fresh+6)
    normprep=[
        'HMR q17 b318','HMR q56 b319','BIT_INVERT b319 if b318',
        'HMR q14 b320','BIT_INVERT b320 if b319',
        f'BIT_STORE0 b{choose}',f'BIT_STORE1 b{choose} if b318',
        f'BIT_STORE1 b{choose} if b319',f'BIT_STORE1 b{choose} if b320',
        f'PUSH_CONDITION if b{choose}',f'CX q16 q{cache8}',f'CX q15 q{cache8}',
        f'CX q15 q{cache16}','POP_CONDITION',
        'HMR q16 b321','BIT_INVERT b321 if b320',
        'HMR q15 b322','BIT_INVERT b322 if b321']
    # When no original correction is needed, P4 still requires erasure.
    # P2=1 XOR x21 XOR x20 on the complete legal input range.
    fallback=[
        'X q14','CX q48 q14','CX q47 q14','X q46','CCX q14 q46 q15','X q46',
        f'HMR q{cache4} b{cleanup4}','X q55',f'CZ q15 q55 if b{cleanup4}','X q55',
        f'HMR q15 b{cleanup3}','X q46',f'CZ q14 q46 if b{cleanup3}','X q46',
        'CX q47 q14','CX q48 q14','X q14',f'HMR q14 b{cleanup3}']
    body=[];branch=0;replacements=[]
    for ix in range(start,stop):
        line=L[ix]
        if ix==41441:
            body +=[f'CX q23 q{cache4}',f'CX q{cache4} q23',line]
            continue
        if 41443<=ix<41448:continue
        if ix==41520:body+=normprep;continue
        if 41521<=ix<41529:continue
        if line=='CCX q15 q55 q16':
            branch+=1;cache,target,b=cache4,16,b4
        elif line=='CCX q19 q59 q20'and branch<=3:cache,target,b=cache8,20,b8
        elif line=='CCX q27 q6 q28'and branch<=3:cache,target,b=cache16,28,b16
        else:
            body.append(line)
            if ix==42031:body+=fallback
            continue
        body +=[f'CX q{cache} q{target}',f'HMR q{cache} b{b}',f'Z q{target} if b{b}']
        replacements.append({'line':ix,'branch':branch,'cache':cache,'target':target})
    assert branch==5 and len(replacements)==11
    entry=I.full_at(L,start)
    assert all(entry[w]==0 for w in [cache4,cache8,cache16])
    records=[]
    for mask in range(32):
        norm={f'b{318+j}':bool(mask>>j&1)for j in range(5)}
        oldq,oldp,oldc=branch_ledger(entry,L[start:stop],norm)
        newq,newp,newc=branch_ledger(entry,body,norm)
        assert oldq==newq,(mask,'quantum endpoint mismatch')
        assert oldp==newp,(mask,'phase mismatch',list(oldp),list(newp))
        assert not oldp and not newp,(mask,'residual phase')
        records.append({'original_random_norm_outcomes':mask,'old_toffoli':oldc,'new_toffoli':newc,'saving':oldc-newc,'every_other_independent_HMR_phase_zero':True})
        print('PROVED',mask,'saving',oldc-newc,flush=True)
    output=L[:start]+body+L[stop:];text='\n'.join(output)+'\n'
    dst=ROOT/'compiler/partial3_cached_normprefix';dst.with_suffix('.kmx').write_text(text)
    circuit=I.km.Circuit(text);circuit.to_file(dst.with_suffix('.kmb'),format='kmb');stats=circuit.operation_statistics()
    saving=sum(r['saving']for r in records)/32
    assert saving==2.6875 and circuit.num_qubits==63
    report={'status':'EXACT_ALL_DOMAIN_ALL_RANDOM_NORM_BRANCHES_AND_HMR_PHASES_PASS',
        'official_verifier':False,'source':str(src),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
        'candidate_kmx_sha256':hashlib.sha256(text.encode()).hexdigest(),'candidate_kmb_sha256':hashlib.sha256(dst.with_suffix('.kmb').read_bytes()).hexdigest(),
        'full_legal_inputs':P.N,'norm_outcome_assignments':32,'all_other_HMR_outcomes':'independent symbolic variables',
        'Q':circuit.num_qubits,'static_toffolis':stats.num_toffoli_like,'T':stats.num_t_like,
        'fine_rotations':stats.num_z_pow(min_clifford_hierarchy_level=4),'exact_expected_toffoli_saving':saving,
        'source_interval':[start,stop],'fixed_cache_slots':[cache4,cache8,cache16],
        'conditional_lifetime_warning':'Do not use a linear HMR lifetime recolorer on this completed circuit. Physical slots are proved unused throughout the entire edited interval.',
        'only_random_X_basis_outcomes_used_for_classical_branches':True,'all_new_HMR_fixups_are_Clifford':True,
        'replacements':replacements,'branches':records,'seconds':time.monotonic()-tic}
    dst.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',{k:v for k,v in report.items()if k not in ['replacements','branches']},flush=True)

if __name__=='__main__':main()
