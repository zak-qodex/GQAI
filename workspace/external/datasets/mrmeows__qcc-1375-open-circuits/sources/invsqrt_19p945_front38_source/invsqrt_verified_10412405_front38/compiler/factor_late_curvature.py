"""Factor two separated curvature products, preserving the compact layout.

The products (g16*x3) and (g37*x3) occur only through their XOR.  Retain
g16 with a CNOT, omit its product, then add (g16 XOR g37)*x3 once.  The
retained function is quadratic in the final raw-address/curvature basis,
so its X-basis erasure has only Clifford phase corrections.

This also retains the four exact history caches from cache_late_curvature.
The emitted component therefore uses 52 AND gates, versus 57 originally.
"""
from pathlib import Path
import os, sys, json, hashlib, itertools, argparse, time

ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'source'
B=R/'baseline'
os.chdir(B)
sys.dont_write_bytecode=True
sys.path[:0]=[str(B/'round7_arithmetic'),str(B/'round6_root'),str(ROOT/'compiler'),str(ROOT/'compiler')]
import address_inplace_physical as I
from affine_reduce import read
from partial_merge_probe import basis, solve
from park_sparse_pair63 import simulate

INPUTS=[61,59,40,62,60,47,48,55]
OUTPUTS=[17,21,23,24,26,35,36,37]
BEGIN,END=31634,32147
MASK=(1<<256)-1

def truth_simulate(entry, lines):
    q=entry[:];phase={};counts={};bits={};stack=[]
    for line in lines:
        p=line.split();op=p[0];w=I.B.qs(line)
        if op=='PUSH_CONDITION':stack.append((bits.get(p[-1],p[-1]),q[:]));continue
        if op=='POP_CONDITION':assert stack.pop()[1]==q;continue
        label=bits.get(p[-1],p[-1]) if ' if ' in line else stack[-1][0] if stack else None
        if op=='HMR':
            assert label is None
            b=p[2];serial=counts.get(b,0);counts[b]=serial+1
            label=(b,serial);bits[b]=label;phase[label]=phase.get(label,0)^q[w[0]]
        elif op in ('NEG','Z','CZ','CCZ'):
            v=MASK
            for j in w:v&=q[j]
            phase[label]=phase.get(label,0)^v
        if op=='X':q[w[0]]^=MASK
        elif op=='CX':q[w[1]]^=q[w[0]]
        elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
        elif op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        elif op in ('R','HMR'):
            if op=='R':assert not q[w[0]]
            q[w[0]]=0
    assert not stack
    return q,{k:v for k,v in phase.items() if v}

def make_body(oldbody, include_affine_caches=True):
    n,nodes,outs=read(ROOT/'compiler/late_curvature_xag.txt');assert n==8
    vals=[MASK]+[sum(1<<x for x in range(256) if x>>j&1) for j in range(n)]
    bas=basis(vals);relations=[]
    def ev(expr):
        v=0
        for j in expr:v^=vals[j]
        return v
    for j,(a,b) in enumerate(nodes):
        v=ev(a)&ev(b);c=solve(bas,v);vals.append(v)
        if c is not None:
            relations.append(dict(node=j,terms=[i for i in range(c.bit_length()) if c>>i&1]))
        else:
            t=v;co=1<<(n+j+1)
            while t:
                k=t.bit_length()-1
                if k in bas:t^=bas[k][0];co^=bas[k][1]
                else:bas[k]=(t,co);break
    assert len(relations)==4
    if not include_affine_caches:relations=[]
    initial=[0]*68
    for j,w in enumerate(INPUTS):initial[w]=vals[j+1]
    target_state,_=truth_simulate(initial,oldbody)
    final_wires=INPUTS+OUTPUTS
    terms=[()]+[(w,) for w in final_wires]+list(itertools.combinations(final_wires,2))
    cols=[MASK]+[target_state[w] for w in final_wires]+[target_state[a]&target_state[b] for a,b in itertools.combinations(final_wires,2)]
    cached_value=vals[8+7+1]  # Original AND7 = reduced node16 = q17 at31670.
    relation=solve(basis(cols),cached_value);assert relation is not None
    repair=[terms[j] for j in range(len(terms)) if relation>>j&1]
    cache=67;bit=7800
    init=[f'R q{cache}'];by_node={r['node']:r for r in relations};cacheid={}
    for k,r in enumerate(relations):
        c=63+k;cacheid[r['node']]=c;init.append(f'R q{c}')
        for v in r['terms']:
            if v==0:init.append(f'X q{c}')
            elif v<=n:init.append(f'CX q{INPUTS[v-1]} q{c}')
    counter=0;replacement=[]
    for offset,line in enumerate(oldbody):
        if not line.startswith('CCX '):replacement.append(line);continue
        a,b,t=I.B.qs(line)
        watchers=[cacheid[r['node']] for r in relations if n+counter+1 in r['terms']]
        replacement +=[f'CX q{t} q{c}' for c in watchers]
        if counter==8:
            assert offset+BEGIN==31674 and line=='CCX q17 q40 q21'
            assert not watchers
            replacement.append(f'CX q17 q{cache}')
        elif counter==30:
            assert offset+BEGIN==31848 and line=='CCX q38 q40 q21'
            assert not watchers
            replacement +=[f'CX q{cache} q38',line,f'CX q{cache} q38']
        elif counter in by_node:
            c=cacheid[counter];bmeas=700+counter
            replacement +=[f'CX q{c} q{t}',f'HMR q{c} b{bmeas}',f'CZ q{a} q{b} if b{bmeas}']
        else:replacement.append(line)
        replacement +=[f'CX q{t} q{c}' for c in watchers]
        counter+=1
    assert counter==57
    replacement.append(f'HMR q{cache} b{bit}')
    for term in repair:
        op='NEG' if not term else 'Z' if len(term)==1 else 'CZ'
        replacement.append(op+(' '+' '.join(f'q{w}' for w in term) if term else '')+f' if b{bit}')
    body=init+replacement
    new_state,new_phase=truth_simulate(initial,body)
    old_state,old_phase=truth_simulate(initial,oldbody)
    assert new_state==old_state,[(i,(a^b).bit_count()) for i,(a,b) in enumerate(zip(new_state,old_state)) if a!=b]
    assert new_phase==old_phase,[(str(k),(v^old_phase.get(k,0)).bit_count()) for k,v in new_phase.items() if v!=old_phase.get(k,0)]
    return body,dict(affine_history_caches=relations,factor_cache_wire=cache,factor_cache_truth_hex=hex(cached_value),factor_cache_quadratic_repair=repair,
                    removed_original_AND=8,combined_original_AND=30,all_256_addresses_and_independent_HMR_phases_pass=True,
                    old_component_Toffoli=57,new_component_Toffoli=sum(l.startswith('CCX ') for l in body))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,default=ROOT/'compiler/partial_merge3_trimmed.kmx');ap.add_argument('--output',type=Path,default=ROOT/'compiler/partial3_curvature52');a=ap.parse_args();tic=time.monotonic()
    src=a.source;L=src.read_text().splitlines();ref=(R/'invsqrt.kmx').read_text().splitlines();oldbody=ref[BEGIN:END]
    hits=[i for i in range(len(L)-len(oldbody)+1) if L[i:i+len(oldbody)]==oldbody];assert len(hits)==1,hits
    start=hits[0];end=start+len(oldbody);body,proof=make_body(oldbody)
    entry=I.full_at(L,start)
    entry +=[0]*(68-len(entry))
    oldend,oldphase=simulate(entry,oldbody);newend,newphase=simulate(entry,body)
    assert newend==oldend,'Full-domain quantum endpoint differs'
    assert newphase==oldphase,'Independent HMR phase differs'
    candidate=L[:start]+body+L[end:]
    counts=I.B.live_count(candidate);peak=max(counts);stagepeak=max(counts[start:start+len(body)])
    colored,alloc=I.B.recolor(candidate);text='\n'.join(colored)+'\n'
    a.output.with_suffix('.kmx').write_text(text)
    circuit=I.km.Circuit(text);circuit.to_file(a.output.with_suffix('.kmb'),format='kmb');stats=circuit.operation_statistics()
    (ROOT/'compiler/late_curvature52_compact.kmx').write_text('\n'.join(body)+'\n')
    proof.update(status='EXACT_ALL_LEGAL_INPUTS_AND_ALL_INDEPENDENT_HMR_PHASES_PASS',all_legal_inputs=I.P.N,source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),start=start,end=end,
                 peak_live_before_recolor=peak,whole_circuit_live_peak_within_curvature_stage=stagepeak,component_functions_peak=stagepeak-26,
                 Q=circuit.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),
                 kmx_sha256=hashlib.sha256(text.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),official_verifier=False,seconds=time.monotonic()-tic)
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)

if __name__=='__main__':main()
