"""Use normalization count bits as free prefix-function storage.

The two low count bits are measured in a Gray basis. For either nonzero
outcome, higher count bits are retained until they can be changed by CNOTs
into useful leading-zero prefixes. Every fresh helper AND is erased by a
random-X measurement with a Clifford phase repair. Only the original five
independent normalization outcomes select nonlinear phase corrections.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys,time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'compiler'))
from cache_normalization_prefixes import I,P,branch_ledger
from cache_normalization_sequential import multi_phase

Z=[None,48,47,46,55,61,40,51,59,13,12,11,10,9,8,7,6,5,4,3,2,1]
PFX={1:48,2:18,3:19,4:32,5:20,6:21,8:16,9:23,10:24,11:25,12:26,13:27,14:28,16:15,17:30,18:56,20:14}

def make_branch(dense,fresh):
    out=[];serial=fresh
    def erase(k):
        nonlocal serial
        out.extend([f'HMR q{PFX[k]} b{serial}',f'CZ q{PFX[k-1]} q{Z[k]} if b{serial}']);serial+=1
    def original_erase(k,bit,parent):
        out.append(f'HMR q{PFX[k]} b{bit}')
        controls=[PFX[parent]]+Z[parent+1:k+1]
        if len(controls)==3:out.append('CCZ '+' '.join(f'q{q}'for q in controls)+f' if b{bit}')
        else:
            assert len(controls)==4
            nonlocal serial
            root,a,b,c=controls;tmp=17
            out.extend([f'PUSH_CONDITION if b{bit}',f'CCX q{root} q{a} q{tmp}',f'CCZ q{tmp} q{b} q{c}',f'HMR q{tmp} b{serial}',f'CZ q{root} q{a} if b{serial}','POP_CONDITION']);serial+=1
    # g2=t2 XOR t3 is needed only in the sparse branch. The dense branch
    # keeps binary t2 so that P20=t2 XOR P4 XOR P8 XOR P12 XOR P16.
    if not dense:out.append('CX q16 q14')
    out.append('CX q15 q16')  # P8=t3 XOR t4; P16=t4.
    out.extend(f'X q{q}'for q in Z[1:])
    out.extend(['R q18','X q18','CX q48 q18','CX q47 q18'])
    computed=[3,5,6,9,10,11,12,13,14]if dense else[3,5,9,10,11,12,13,17]
    for k in computed:
        out.extend([f'R q{PFX[k]}',f'CCX q{PFX[k-1]} q{Z[k]} q{PFX[k]}'])
    for k in ([4,8,12,16]if dense else[4,12]):out.append(f'CX q{PFX[k]} q14')
    if dense:
        for k in [2,4,6,8,10,12,14,16,20]:out.append(f'CX q{PFX[k]} q56')
        # g0=t0 XOR t1 is the XOR of the odd prefix tests.
        for k in range(1,22,2):
            if k==1 or k in computed:out.append(f'Z q{PFX[k]}')
            else:out.append(f'CZ q{PFX[k-1]} q{Z[k]}')
        original_erase(20,320,18);original_erase(18,319,16);original_erase(16,322,14)
        for k in [14,13,12,11,10,9]:erase(k)
        original_erase(8,321,6)
        for k in [6,5,4,3]:erase(k)
    else:
        # g1=t1 XOR t2 is P2 XOR P6 XOR P10 XOR P14 XOR P18.
        for k in [2,6,10,14,18]:
            if k in [2,10]:out.append(f'Z q{PFX[k]}')
            else:out.append(f'CZ q{PFX[k-1]} q{Z[k]}')
        original_erase(20,320,17);erase(17);original_erase(16,322,13)
        for k in [13,12,11,10,9]:erase(k)
        original_erase(8,321,5)
        for k in [5,4,3]:erase(k)
    out.extend(['CX q47 q18','CX q48 q18','X q18',f'HMR q18 b{serial}'])
    out.extend(f'X q{q}'for q in Z[1:])
    return out

def make_low_zero(fresh):
    """Retain the already-proved low-two-zero sequential phase algorithm."""
    helpers=[17,18,19,20,21,22]
    out=['CX q15 q16','HMR q14 b320','PUSH_CONDITION if b320','Z q32','Z q16','Z q15']
    out+=multi_phase(16,[13,12,11,10],helpers,fresh)
    out+=multi_phase(15,[5,4,3,2],helpers,fresh+10)
    out+=['POP_CONDITION','HMR q15 b322','PUSH_CONDITION if b322']
    out+=multi_phase(16,[13,12,11,10,9,8,7,6],helpers,fresh+20)
    out+=['POP_CONDITION','HMR q16 b321','PUSH_CONDITION if b321']
    out+=multi_phase(32,[61,40,51,59],helpers,fresh+30)
    out+=['POP_CONDITION','X q14','CX q48 q14','CX q47 q14','X q46','CCX q14 q46 q15','X q46',
          f'HMR q32 b{fresh+40}','X q55',f'CZ q15 q55 if b{fresh+40}','X q55',
          f'HMR q15 b{fresh+41}','X q46',f'CZ q14 q46 if b{fresh+41}','X q46',
          'CX q47 q14','CX q48 q14','X q14',f'HMR q14 b{fresh+42}']
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();tic=time.monotonic()
    raw=a.source.read_text();lines=raw.splitlines();start=lines.index('HMR q17 b318');assert lines[start+1]=='HMR q56 b319'
    stop=next(i for i in range(start+1,len(lines))if lines[i].startswith('SWAP '));old=lines[start:stop]
    fresh=101+max(map(int,re.findall(r'\bb(\d+)\b',raw)));not0,not1=fresh,fresh+1
    dense=make_branch(True,fresh+10);sparse=make_branch(False,fresh+100);low_zero=make_low_zero(fresh+200)
    body=['CX q56 q17','HMR q17 b318',f'BIT_STORE1 b{not0}',f'BIT_INVERT b{not0} if b318','PUSH_CONDITION if b318']+dense+['POP_CONDITION',f'PUSH_CONDITION if b{not0}','CX q14 q56','HMR q56 b319',f'BIT_STORE1 b{not1}',f'BIT_INVERT b{not1} if b319','PUSH_CONDITION if b319']+sparse+['POP_CONDITION',f'PUSH_CONDITION if b{not1}']+low_zero+['POP_CONDITION','POP_CONDITION']
    entry=I.full_at(lines,start);assert all(entry[w]==0 for w in [18,19,20,21,23,24,25,26,27,28,30])
    records=[]
    for mask in range(32):
        norm={f'b{318+j}':bool(mask>>j&1)for j in range(5)}
        oldq,oldp,oldc=branch_ledger(entry,old,norm);newq,newp,newc=branch_ledger(entry,body,norm)
        assert oldq==newq,(mask,'quantum endpoint mismatch',[i for i in range(len(oldq))if oldq[i]!=newq[i]])
        assert not oldp and not newp,(mask,'phase mismatch',[(list(k),v.bit_count())for k,v in newp.items()])
        records.append(dict(norm_assignment=mask,old_toffoli=oldc,new_toffoli=newc,saving=oldc-newc))
        print('PROVED',mask,'old',oldc,'new',newc,'saving',oldc-newc,flush=True)
    result=lines[:start]+body+lines[stop:];text='\n'.join(result)+'\n';c=I.km.Circuit(text);s=c.operation_statistics();saving=sum(r['saving']for r in records)/32
    assert saving==2.5,(saving,records);assert c.num_qubits==63
    assert [l for l in result if l.startswith('Z_POW ')]==[l for l in lines if l.startswith('Z_POW ')]
    a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    proof=dict(status='EXACT_ALL_LEGAL_ALL_NORM_BRANCHES_AND_ALL_OTHER_HMR_PHASES_PASS',official_verifier=False,source=str(a.source),source_sha256=hashlib.sha256(raw.encode()).hexdigest(),source_interval=[start,stop],replacement_interval=[start,start+len(body)],all_legal_inputs=P.N,independent_norm_outcome_assignments=32,all_other_HMR_outcomes='independent symbolic variables',all_new_helper_HMR_repairs_Clifford=True,only_original_independent_norm_outcomes_select_nonlinear_phase_corrections=True,Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,rotations=s.num_z_pow(min_clifford_hierarchy_level=4),all_fine_angles_unchanged=True,exact_expected_Toffoli_saving=saving,branches=records,kmx_sha256=hashlib.sha256(text.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),seconds=time.monotonic()-tic)
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print('RESULT',{k:v for k,v in proof.items()if k!='branches'},flush=True)

if __name__=='__main__':main()
