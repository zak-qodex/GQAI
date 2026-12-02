"""Conditionally use sequential high-flag phase erasure for normalization.

When the two lowest normalization measurement outcomes are zero, retain P8
and P16 as quantum phase roots while erasing higher flags in sequence. This
uses the available prefix functions directly instead of building their whole
prefix chain. All temporary AND and cache erasures have Clifford fixups.
"""
from pathlib import Path
import sys,json,hashlib,re,time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'compiler'))
from cache_normalization_prefixes import I,P,branch_ledger

def multi_phase(root,data,helpers,first_bit):
    """A Z phase controlled by root and every complemented data input."""
    assert len(set([root]+data+helpers))==1+len(data)+len(helpers)
    controls=[root]+data;out=[f'X q{w}'for w in data];nodes=[];value=root
    for j,w in enumerate(controls[1:-2]):
        target=helpers[j];out.append(f'CCX q{value} q{w} q{target}');nodes.append((value,w,target));value=target
    out.append(f'CCZ q{value} q{controls[-2]} q{controls[-1]}')
    for j,(left,right,target)in enumerate(reversed(nodes)):
        out +=[f'HMR q{target} b{first_bit+j}',f'CZ q{left} q{right} if b{first_bit+j}']
    out +=[f'X q{w}'for w in data]
    return out

def main():
    tic=time.monotonic();src=ROOT/'compiler/partial3_cached_pass12.kmx';L=src.read_text().splitlines();start,stop=41437,42037
    cache4,cache8,cache16=32,33,34;fresh=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
    choose,b4,b8,b16,cleanup4,cleanup3,not0,not2,sel2,sel3=range(fresh,fresh+10)
    helperbits=fresh+10;helpers=[17,18,19,20,21,22]
    xstarts=[i for i in range(41529,42037)if L[i]=='X q48'];assert len(xstarts)==10
    phase_bodies=[]
    for j,n in enumerate([21,20,18]):
        old=L[xstarts[2*j]:xstarts[2*j+1]+n];body=[];hit=0
        for l in old:
            if l=='CCX q15 q55 q16':cache,target,b=cache4,16,b4
            elif l=='CCX q19 q59 q20':cache,target,b=cache8,20,b8
            elif l=='CCX q27 q6 q28':cache,target,b=cache16,28,b16
            else:body.append(l);continue
            body +=[f'CX q{cache} q{target}',f'HMR q{cache} b{b}',f'Z q{target} if b{b}'];hit+=1
        assert hit==3 and not any(l.startswith('BIT_INVERT')for l in old)
        phase_bodies.append(body)
    body=[]
    for ix in range(start,41520):
        if ix==41441:body +=[f'CX q23 q{cache4}',f'CX q{cache4} q23',L[ix]]
        elif not 41443<=ix<41448:body.append(L[ix])
    body +=[
        'HMR q17 b318','HMR q56 b319','BIT_INVERT b319 if b318',
        f'BIT_STORE0 b{choose}',f'BIT_STORE1 b{choose} if b318',f'BIT_STORE1 b{choose} if b319',
        f'PUSH_CONDITION if b{choose}',
        'HMR q14 b320','BIT_INVERT b320 if b319',
        f'CX q16 q{cache8}',f'CX q15 q{cache8}',f'CX q15 q{cache16}',
        'HMR q16 b321','BIT_INVERT b321 if b320','HMR q15 b322','BIT_INVERT b322 if b321',
        f'BIT_STORE1 b{not0}',f'BIT_INVERT b{not0} if b318',
        f'BIT_STORE1 b{not2}',f'BIT_INVERT b{not2} if b320',
        f'BIT_STORE0 b{sel2}',f'BIT_STORE0 b{sel3}',f'PUSH_CONDITION if b{not0}',
        f'BIT_STORE1 b{sel2} if b320',f'PUSH_CONDITION if b{not2}',
        f'BIT_STORE1 b{sel3} if b319','POP_CONDITION','POP_CONDITION']
    for selector,pbody in zip(['b318',f'b{sel2}',f'b{sel3}'],phase_bodies):
        body +=[f'PUSH_CONDITION if {selector}']+pbody+['POP_CONDITION']
    body +=['POP_CONDITION',f'BIT_INVERT b{choose}',f'PUSH_CONDITION if b{choose}',
             'CX q15 q16','HMR q14 b320','PUSH_CONDITION if b320',
             f'Z q{cache4}','Z q16','Z q15']
    # Binary count bit2 = P4 XOR P8 XOR P12 XOR P16 XOR P20.
    body +=multi_phase(16,[13,12,11,10],helpers,helperbits)
    body +=multi_phase(15,[5,4,3,2],helpers,helperbits)
    body +=['POP_CONDITION','HMR q15 b322','PUSH_CONDITION if b322']
    body +=multi_phase(16,[13,12,11,10,9,8,7,6],helpers,helperbits)
    body +=['POP_CONDITION','HMR q16 b321','PUSH_CONDITION if b321']
    body +=multi_phase(cache4,[61,40,51,59],helpers,helperbits)
    body +=['POP_CONDITION',
        'X q14','CX q48 q14','CX q47 q14','X q46','CCX q14 q46 q15','X q46',
        f'HMR q{cache4} b{cleanup4}','X q55',f'CZ q15 q55 if b{cleanup4}','X q55',
        f'HMR q15 b{cleanup3}','X q46',f'CZ q14 q46 if b{cleanup3}','X q46',
        'CX q47 q14','CX q48 q14','X q14',f'HMR q14 b{cleanup3}','POP_CONDITION']
    entry=I.full_at(L,start);assert all(entry[w]==0 for w in [cache4,cache8,cache16]);records=[]
    for mask in range(32):
        norm={f'b{318+j}':bool(mask>>j&1)for j in range(5)}
        oldq,oldp,oldc=branch_ledger(entry,L[start:stop],norm);newq,newp,newc=branch_ledger(entry,body,norm)
        assert oldq==newq,(mask,'endpoint mismatch')
        assert oldp==newp and not newp,(mask,'phase mismatch',list(oldp),list(newp))
        records.append({'original_random_norm_assignment':mask,'old_toffoli':oldc,'new_toffoli':newc,'saving':oldc-newc,'every_other_independent_HMR_phase_zero':True})
        print('PROVED',mask,'saving',oldc-newc,flush=True)
    output=L[:start]+body+L[stop:];text='\n'.join(output)+'\n';dst=ROOT/'compiler/partial3_cached_normstream'
    dst.with_suffix('.kmx').write_text(text);c=I.km.Circuit(text);c.to_file(dst.with_suffix('.kmb'),format='kmb');stats=c.operation_statistics()
    saving=sum(r['saving']for r in records)/32;assert saving==3.09375 and c.num_qubits==63
    report={'status':'EXACT_ALL_DOMAIN_ALL_RANDOM_NORM_BRANCHES_AND_HMR_PHASES_PASS','official_verifier':False,
        'source':str(src),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
        'candidate_kmx_sha256':hashlib.sha256(text.encode()).hexdigest(),'candidate_kmb_sha256':hashlib.sha256(dst.with_suffix('.kmb').read_bytes()).hexdigest(),
        'full_legal_inputs':P.N,'norm_outcome_assignments':32,'all_other_HMR_outcomes':'independent symbolic variables',
        'Q':c.num_qubits,'static_toffolis':stats.num_toffoli_like,'T':stats.num_t_like,'fine_rotations':stats.num_z_pow(min_clifford_hierarchy_level=4),
        'exact_expected_toffoli_saving':saving,'source_interval':[start,stop],'fixed_cache_slots':[cache4,cache8,cache16],
        'conditional_lifetime_warning':'Do not run a linear HMR lifetime recolorer after this physical edit.',
        'all_new_helper_and_cache_HMR_fixups_Clifford':True,'normalization_measurement_basis_is_adaptive':True,
        'branches':records,'seconds':time.monotonic()-tic}
    dst.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',{k:v for k,v in report.items()if k!='branches'},flush=True)

if __name__=='__main__':main()
