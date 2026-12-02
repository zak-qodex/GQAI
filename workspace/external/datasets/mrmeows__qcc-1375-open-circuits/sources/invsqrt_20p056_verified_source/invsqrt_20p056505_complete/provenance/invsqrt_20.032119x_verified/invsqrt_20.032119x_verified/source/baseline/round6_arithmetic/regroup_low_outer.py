#!/usr/bin/env python3
"""Merge the two lowest old-family carry-save groups, preserving coefficients.

Rows4..0 share the existing eleven-bit active word. The removed group's
128-unit bias enters as a literal constant in the existing sparse merge.
The initial and final coefficient words are unchanged, so all frozen lookup
and address certificates remain applicable. Measurements in the replacement
are local AND erasures or the original exact flag-parking bridges.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
from fractions import Fraction
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['official/kickmix','radical_newton','radical_phase','radical_norm']]
import kickmix as km
from signed_digit_helpers import folded_gadd
from carry_save import sparse_add
from address_probe import states_at,N
from address_park import outer_runs
import borrow_allocator as B

RWORD={j:q for j,q in enumerate([53,29,30,31,59,32,33,34,35,36,39,72,67,40,45,70,77],1)}
EXPECTED_L=[61,46,62,57,22,23,47,48,24,25,66,49,63,50,26,27,51,52,28,58]
FLAGS=[41,64,60,65]

def sparse_add_with_cin(b,terms,target,cin):
    """Sparse Gidney add with a live carry-in, preserving all sources."""
    t=list(target);n=len(t);c=b.alloc_qubits(max(0,n-2))
    def carry(i):return cin if i==0 else c[i-1]
    for i in range(n-2):
        a=terms.get(i);ci=carry(i);co=c[i]
        if a is not None:
            b.cx(ci,a);b.cx(ci,t[i]);b.init_and(a,t[i],co);b.cx(ci,co)
        else:b.init_and(ci,t[i],co)
    i=n-2;a=terms.get(i);ci=carry(i)
    if a is not None:
        b.cx(ci,a);b.cx(ci,t[i]);b.ccx(a,t[i],t[-1]);b.cx(ci,t[-1]);b.cx(ci,a);b.cx(a,t[i])
    else:b.ccx(ci,t[i],t[-1]);b.cx(ci,t[i])
    if n-1 in terms:b.cx(terms[n-1],t[-1])
    for i in reversed(range(n-2)):
        a=terms.get(i);ci=carry(i);co=c[i]
        if a is not None:
            b.cx(ci,co);b.del_and(a,t[i],co);b.cx(ci,a);b.cx(a,t[i])
        else:b.del_and(ci,t[i],co);b.cx(ci,t[i])
    b.free(c)

def find_block(lines,pattern,start=0):
    hits=[i for i in range(start,len(lines)-len(pattern)+1)if lines[i:i+len(pattern)]==pattern]
    assert len(hits)==1,(pattern,hits)
    return hits[0]

def boundaries(lines):
    runs=outer_runs(lines);assert runs[0][2]==EXPECTED_L
    start=find_block(lines,['X q43','CX q34 q35','CCX q4 q35 q55','CX q34 q55','CX q34 q35'],runs[0][0])
    phase=lines.index('CCX q64 q58 q69',start)
    phase_end=lines.index('CZ q64 q58 if b0',phase)+1
    end=find_block(lines,['X q43','CX q33 q34','CCX q5 q34 q43','CX q33 q43','CX q33 q34'],phase_end)+1
    return start,phase,phase_end,end

def component(lines,start,phase,phase_end,end,virtual_top=False,borrow_bias=False,swap_rounding=False):
    n=1+max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))))
    firstbit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    b=km.CircuitBuilder();ext=b.create_quantum_register(n,name='external')
    q=lambda i:ext[i]
    low=km.array([q(i)for i in EXPECTED_L]);active=km.array(list(low[:9])+[q(43)]+([]if virtual_top else[q(56)]))
    def condition(m,fn):b.push_condition(m);fn();b.pop_condition()
    def row(i,inverse):
        sh=13-i;a=q(RWORD[sh-1]);c=q(RWORD[sh]);control=q(i)
        use_swap=swap_rounding is True or bool(swap_rounding) and (i,inverse) in swap_rounding
        if use_swap:
            b.cswap(control,a,c);rounding=a
        else:
            rounding=b.alloc_qubits(1)[0]
            b.cx(a,c);b.init_and(control,c,rounding);b.cx(a,rounding);b.cx(a,c)
        b.cx(control,active)
        folded_gadd(b,[q(RWORD[j])for j in range(sh+1,18)],active,rounding,sub=inverse)
        b.cx(control,active)
        if use_swap:b.cswap(control,a,c)
        else:
            b.cx(a,c);b.cx(a,rounding);b.del_and(control,c,rounding);b.cx(a,c);b.free(rounding)
    def bridge12(inverse):
        if not inverse:
            b.init_and(q(76),q(1),q(64));b.cx(q(64),q(1))
            b.init_and(q(76),q(2),q(65));m=b.alloc_bits(1)[0];b.hmr(q(76),m);b.cx(q(65),q(2))
            def fix():b.z(q(64));b.z(q(65));b.cz(q(64),q(65))
            condition(m,fix);b.free(m)
        else:
            b.x(q(64));b.x(q(65));b.init_and(q(64),q(65),q(60));b.x(q(60));b.x(q(64));b.x(q(65))
            b.cx(q(64),q(1));m=b.alloc_bits(1)[0];b.hmr(q(64),m);b.cx(q(65),q(2))
            condition(m,lambda:b.cz(q(60),q(1)));b.hmr(q(65),m);condition(m,lambda:b.cz(q(60),q(2)));b.free(m)
    def bridge0(inverse):
        if not inverse:
            b.x(q(0));b.init_and(q(65),q(0),q(60));b.x(q(0))
            b.cx(q(60),q(0));b.cx(q(65),q(0));b.cx(q(60),q(65))
        else:
            b.cx(q(60),q(65));b.cx(q(65),q(0));b.cx(q(60),q(0))
            m=b.alloc_bits(1)[0];b.hmr(q(60),m);b.x(q(0));condition(m,lambda:b.cz(q(65),q(0)));b.x(q(0));b.free(m)
    def create_top():
        b.x(q(4));b.x(q(43));b.init_and(q(4),q(43),q(56));b.x(q(43));b.x(q(4))
    def erase_top():
        m=b.alloc_bits(1)[0];b.hmr(q(56),m)
        def fix():b.neg();b.z(q(4));b.z(q(43));b.cz(q(4),q(43))
        condition(m,fix);b.free(m)
    b.x(q(43))
    row(4,False);row(3,False);bridge12(False);row(2,False);row(1,False);bridge0(False);row(0,False)
    terms={0:True,2:q(43),3:q(56),5:q(38),6:q(44),8:q(37),9:q(42)}
    def merge(inverse=False):
        if not borrow_bias:return sparse_add(b,terms,low[7:],sub=inverse)
        # A literal one in bit7 makes its carry into bit8 equal old L[7].
        # Borrow that existing input bit rather than copying it to an ancilla.
        if inverse:b.x(low[7:])
        sparse_add_with_cin(b,{i-1:v for i,v in terms.items()if i},low[8:],low[7])
        b.x(low[7])
        if inverse:b.x(low[7:])
    if virtual_top:create_top()
    merge()
    if virtual_top:erase_top()
    with b.mark('REGROUP_PHASE'):pass
    if virtual_top:create_top()
    merge(True)
    if virtual_top:erase_top()
    row(0,True);bridge0(True);row(1,True);row(2,True);bridge12(True);row(3,True);row(4,True)
    b.x(q(43))
    # Both bias carries are zero after reverse rows. Closing these zero
    # lifetimes exposes their space to the following old-family stages.
    m=b.alloc_bits(1)[0];b.hmr(q(43),m)
    if not virtual_top:b.hmr(q(56),m)
    b.free(m)
    raw=[l for l in str(b.finish_circuit()).splitlines()if not l.startswith(('APPEND_TO_REGISTER','REGISTER'))]
    raw=[re.sub(r'\bb(\d+)\b',lambda m:'b'+str(firstbit+int(m[1])),l)for l in raw]
    marker=raw.index('INFO_TAG "@enter:REGROUP_PHASE"');assert raw[marker+1]=='INFO_TAG "@exit:REGROUP_PHASE"'
    new=raw[:marker]+lines[phase:phase_end]+raw[marker+2:]
    return new,marker,dict(original_interval=[start,end],old_phase=[phase,phase_end],new_relative_phase=marker,
      first_fresh_measurement_bit=firstbit,new_block_lines=len(new),removed_carry_positions=[7,8],
      retained_carry_positions=[9,10,12,13,15,16],literal_bias_physical_units=128,
      merged_rows=[4,3,2,1,0],active_word=EXPECTED_L[:9]+[43]+([]if virtual_top else[56]),
      virtual_top=virtual_top,borrow_bias_carry=borrow_bias,
      borrowed_rounding_mux=True if swap_rounding is True else sorted([('i'if inv else'f')+str(i)for i,inv in swap_rounding])if swap_rounding else False,
      top_identity='q56=NOR(q4,q43)'if virtual_top else None)

def check_classical_lifetimes(lines,start,end,replacement,phase,phase_end):
    assigned=set()
    for l in lines[start:end]:
        if l.startswith('HMR '):assigned.add(int(re.search(r'\bb(\d+)\b',l)[1]))
    preserved={int(re.search(r'\bb(\d+)\b',l)[1])for l in lines[phase:phase_end]if l.startswith('HMR ')}
    for bit in sorted(assigned-preserved):
        pat=re.compile(rf'\bb{bit}\b')
        first=next((l for l in lines[end:]if pat.search(l)),None)
        assert first is None or(first.startswith('HMR ')and first.split()[2]==f'b{bit}'),(bit,'removed outcome has future reader',first)
    return dict(removed_outcome_slots_checked=len(assigned-preserved),preserved_phase_slots=len(preserved))

def transform(lines,virtual_top=False,borrow_bias=False,swap_rounding=False):
    start,phase,phase_end,end=boundaries(lines)
    body,phase_at,meta=component(lines,start,phase,phase_end,end,virtual_top,borrow_bias,swap_rounding)
    meta['classical_lifetimes']=check_classical_lifetimes(lines,start,end,body,phase,phase_end)
    result=lines[:start]+body+lines[end:]
    old_phase=states_at(lines,phase);new_phase=states_at(result,start+phase_at)
    phase_wires=sorted(set(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines[phase:phase_end])))))
    assert all(old_phase[q]==new_phase[q]for q in phase_wires),('phase input differs',[(q,(old_phase[q]^new_phase[q]).bit_count())for q in phase_wires if old_phase[q]!=new_phase[q]])
    old_end=states_at(lines,end);new_end=states_at(result,start+len(body))
    old_end += [0]*(len(new_end)-len(old_end))
    assert old_end==new_end,('Endpoint differs',[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(old_end,new_end))if a!=b])
    # Independently inspect every R in the new arithmetic, rather than relying
    # on a simulator's reset semantics. No input-dependent value is discarded.
    state=states_at(result,start);full=(1<<N)-1;stack=[];resets=0
    for ix,l in enumerate(body,start):
        op=l.split()[0];w=B.qs(l)
        if op=='R':assert state[w[0]]==0,('Nonzero reset',ix,l);resets+=1
        elif op=='X':state[w[0]]^=full
        elif op=='CX':state[w[1]]^=state[w[0]]
        elif op=='CCX':state[w[2]]^=state[w[0]]&state[w[1]]
        elif op=='CSWAP':
            c,a,b=w;v=state[c]&(state[a]^state[b]);state[a]^=v;state[b]^=v
        elif op=='HMR':state[w[0]]=0
        elif op=='PUSH_CONDITION':stack.append(state[:])
        elif op=='POP_CONDITION':assert stack.pop()==state,('Conditional basis change',ix)
    assert not stack and state==new_end
    oldc=km.Circuit('\n'.join(lines[start:end])+'\n');newc=km.Circuit('\n'.join(body)+'\n')
    meta.update(status='EXACT_COMPONENT_PASS',full_legal_inputs=N,identical_phase_input_wires=phase_wires,
      identical_all_wire_endpoint=True,old_static_toffolis=oldc.operation_statistics().num_toffoli_like,
      new_static_toffolis=newc.operation_statistics().num_toffoli_like,
      zero_resets_independently_certified=resets,
      old_block_peak=max(B.live_count(lines)[start:end]),new_block_peak=max(B.live_count(result)[start:start+len(body)]))
    return result,meta

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--virtual-top',action='store_true');p.add_argument('--borrow-bias',action='store_true')
    p.add_argument('--swap-rounding',action='store_true')
    p.add_argument('--swap-rows',default='',help='Comma-separated f0..f4/i0..i4 selective borrowed rounding rows')
    a=p.parse_args();assert not(a.swap_rounding and a.swap_rows)
    swaps=True if a.swap_rounding else {(int(v[1:]),v[0]=='i')for v in a.swap_rows.split(',')if v}
    assert swaps is True or all(0<=i<=4 for i,inv in swaps)
    source=a.input.read_text();lines,meta=transform(source.splitlines(),a.virtual_top,a.borrow_bias,swaps)
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(lines)+'\n')
    colored,alloc=B.recolor(lines);c=km.Circuit('\n'.join(colored)+'\n');s=c.operation_statistics()
    a.output.with_suffix('.kmx').write_text(str(c));c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    meta.update(source_sha256=hashlib.sha256(source.encode()).hexdigest(),Q=c.num_qubits,static_toffolis=s.num_toffoli_like,
      T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.proof.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(meta,indent=2),flush=True)

if __name__=='__main__':main()
