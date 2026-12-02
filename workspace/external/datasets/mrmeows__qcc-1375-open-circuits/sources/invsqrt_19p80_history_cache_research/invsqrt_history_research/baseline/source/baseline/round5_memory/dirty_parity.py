"""Replace dirty-wire C3X gadgets using conditionally affine borrowed parities.

For arbitrary live-wire parity D, the three gates
  CCX(a,b,D); CCX(D,t,u); CCX(a,b,D)
add a*b*t XOR D_initial*t to u.  If D_initial*t is affine in restored
live wires, its cancellation is Clifford.  D is prepared/restored by CNOTs
on one of its constituent wires. Every identity is certified on all legal
inputs, and the same parity frame is restored before applying correction.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d) for d in ['radical_phase','radical_norm','official/kickmix']]
from address_probe import states_at,N
import borrow_allocator as B
import kickmix as km

def xor_selected(values,mask):
    out=0
    while mask:
        bit=mask&-mask;out^=values[bit.bit_length()-1];mask^=bit
    return out

def parity_kernel(state,wires,t):
    full=(1<<N)-1;n=len(wires)+1;affine=[full]+[state[q] for q in wires]
    columns=affine+[state[t]&state[q] for q in wires]
    basis={};relations=[]
    for i,value in enumerate(columns):
        v=value;comb=1<<i
        while v:
            pivot=v.bit_length()-1
            if pivot in basis:v^=basis[pivot][0];comb^=basis[pivot][1]
            else:basis[pivot]=(v,comb);break
        if not v and comb>>n:relations.append(comb)
    # All dependencies are exact complete-domain bitset equalities.
    return n,affine,relations

def transform(lines):
    matches=[]
    for i in range(len(lines)-3):
        block=lines[i:i+4]
        if not all(l.startswith('CCX ') and ' if 'not in l for l in block):continue
        a,b,d=B.qs(block[0]);v=B.qs(block[1])
        if v[0]!=d:continue
        _,t,u=v
        if block[2]!=block[0] or block[3]!=block[1] or len({a,b,d,t,u})!=5:continue
        matches.append((i,a,b,d,t,u))
    replacements={};records=[]
    for i,a,b,d,t,u in matches:
        state=states_at(lines,i);active=set(range(22))
        for l in lines[:i]:
            if l.startswith(('REGISTER','APPEND_TO_REGISTER','INFO_TAG')):continue
            active.update(B.qs(l))
            if l.startswith('HMR '):active.remove(B.qs(l)[0])
        wires=sorted(active-{u});n,affine,relations=parity_kernel(state,wires,t)
        combos=set(relations)
        if len(relations)<=18:
            values=[0]
            for r in relations:values += [v^r for v in values]
            combos.update(values)
        else:
            combos.update(x^y for x,y in itertools.combinations(relations,2))
        best=None
        for value in combos:
            pmask=value>>n;parity=[q for j,q in enumerate(wires) if pmask>>j&1]
            eligible=set(parity)-{a,b,t,u}
            if not eligible:continue
            correction=value&((1<<n)-1);terms=[q for j,q in enumerate(wires,1) if correction>>j&1]
            pivot=min(eligible)
            score=(2*(len(parity)-1)+len(terms)+(correction&1),len(parity),parity,pivot)
            if best is None or score<best[0]:best=(score,pivot,parity,correction,terms)
        rec=dict(line=i,controls=[a,b,t],target=u,old_dirty=d,eligible=wires,
                 kernel_dimension=len(relations),full_domain_inputs=N)
        if best is None:
            rec['changed']=False;records.append(rec);print('NO_PARITY',i,'kernel',len(relations),flush=True);continue
        _,pivot,parity,correction,terms=best
        D=0
        for q in parity:D^=state[q]
        assert D&state[t]==xor_selected(affine,correction)
        prep=[f'CX q{q} q{pivot}' for q in parity if q!=pivot]
        gates=prep+[f'CCX q{a} q{b} q{pivot}',f'CCX q{pivot} q{t} q{u}',f'CCX q{a} q{b} q{pivot}']+list(reversed(prep))
        if correction&1:gates.append(f'X q{u}')
        gates += [f'CX q{q} q{u}' for q in terms]
        rec.update(changed=True,pivot=pivot,parity=parity,constant=correction&1,
                   correction=terms,saved_toffolis=1,new_gates=gates)
        replacements[i]=gates;records.append(rec);print('CHANGE',rec,flush=True)
    out=[];i=0
    while i<len(lines):
        if i in replacements:out+=replacements[i];i+=4
        else:out.append(lines[i]);i+=1
    return out,dict(patterns=len(matches),saved_toffolis=len(replacements),checks=records)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    source=Path(a.input);c=km.Circuit.from_file(source);lines,report=transform(str(c).splitlines())
    out=Path(a.output);text='\n'.join(lines)+'\n';out.with_suffix('.kmx').write_text(text)
    c=km.Circuit(text);c.to_file(out.with_suffix('.kmb'),format='kmb');s=c.operation_statistics()
    report.update(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,
                  fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),
                  source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  sha256=hashlib.sha256(out.with_suffix('.kmb').read_bytes()).hexdigest())
    out.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='checks'}),flush=True)
if __name__=='__main__':main()
