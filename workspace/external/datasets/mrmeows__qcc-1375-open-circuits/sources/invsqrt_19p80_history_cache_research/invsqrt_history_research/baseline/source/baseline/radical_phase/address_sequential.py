"""Sequential quadratic decoding of parked input address bits.

A parity of two unavailable address bits can have a quadratic representation
even when either bit individually does not.  Decode that parity, use it as a
new signal to recover one constituent, and undo the parity with one CNOT.
The resulting identity is independently certified on every legal input.
"""
from pathlib import Path
import argparse,itertools,json,random
import numpy as np
import address_quadratic as A

HERE=Path(__file__).resolve().parent

def synthesize(values,variables,target,attempts=20000,seed=6041):
    n=len(variables);full=(1<<256)-1;lb={}
    A.add(lb,full,1<<n)
    for i,q in enumerate(variables):A.add(lb,values[q],1<<i)
    assert len(lb)==n+1
    pairs=list(itertools.combinations(range(n),2));qb={};kernels=[]
    for k,(i,j) in enumerate(pairs):
        v,_=A.reduce(lb,values[variables[i]]&values[variables[j]])
        v,co=A.add(qb,v,1<<k)
        if not v:kernels.append(co)
    rem,_=A.reduce(lb,target);rem,pm=A.reduce(qb,rem)
    if rem:return None
    best=pm;rows=A.matrix(pm,pairs,n);best_rows=rows[:];best_rank=A.rank(rows)
    rng=random.Random(seed);kernel_rows=[A.matrix(k,pairs,n) for k in kernels]
    for trial in range(attempts if kernels else 0):
        k=rng.randrange(len(kernels));pm^=kernels[k]
        rows=[a^b for a,b in zip(rows,kernel_rows[k])];rank=A.rank(rows)
        if rank<best_rank:best=pm;best_rows=rows[:];best_rank=rank
        if trial%100==99:pm=best;rows=best_rows[:]
    residual=target
    for k,(i,j) in enumerate(pairs):
        if best>>k&1:residual^=values[variables[i]]&values[variables[j]]
    rem,linear=A.reduce(lb,residual);assert not rem
    products,diag=A.factor(best,pairs,n);linear^=diag
    def terms(mask):return [q for i,q in enumerate(variables) if mask>>i&1]
    return {'products':[[terms(a),terms(b)] for a,b in products],
            'linear':terms(linear),'constant':bool(linear>>n&1),
            'toffolis':len(products),'rank':best_rank}

def evaluate(relation,values,full):
    out=full.copy() if relation['constant'] and isinstance(full,np.ndarray) else (full if relation['constant'] else 0)
    for q in relation['linear']:out^=values[q]
    for a,b in relation['products']:
        va=0;vb=0
        for q in a:va^=values[q]
        for q in b:vb^=values[q]
        out^=va&vb
    return out

def build(attempts=20000):
    z=np.load(HERE/'address_state.npz');bits=z['bits'];addr=z['addr'];_,ix=np.unique(addr,return_index=True)
    original={q:sum(int(b)<<i for i,b in enumerate(bits[q,ix])) for q in list(A.LW)+list(range(14,22))}
    values=original.copy();variables=sorted(set(A.LW)|{14,15});steps=[]
    first=synthesize(values,variables,original[16]^original[19],attempts)
    assert first is not None
    first.update(target=16,function=[16,19]);steps.append({'relation':first})
    values[16]=original[16]^original[19];variables.append(16)
    second=synthesize(values,variables,original[19],attempts)
    assert second is not None
    second.update(target=19,function=[19]);steps.append({'relation':second})
    values[19]=original[19];steps.append({'cx':[19,16]});values[16]^=values[19];variables.append(19)
    saved={r['target']:r for r in json.loads((HERE/'address_quadratic5e.json').read_text())['relations']}
    for q in [17,18,20,21]:
        # The already certified 23-signal basis needs only nine products;
        # adding decoded signals is unnecessary for these four outputs.
        r=saved[q].copy()
        assert r is not None,q
        r.update(target=q,function=[q]);steps.append({'relation':r});values[q]=original[q];variables.append(q)
    # Validate the complete decoder with independent full-domain array algebra.
    v={q:bits[q].copy() for q in list(A.LW)+[14,15]};full=np.ones(A.N,dtype=np.uint8)
    for step in steps:
        if 'cx' in step:
            a,b=step['cx'];v[b]^=v[a]
        else:
            r=step['relation'];v[r['target']]=evaluate(r,v,full)
            truth=np.bitwise_xor.reduce(bits[r['function']],axis=0)
            assert np.array_equal(v[r['target']],truth)
    for q in range(16,22):assert np.array_equal(v[q],bits[q]),q
    toff=sum(s['relation']['toffolis'] for s in steps if 'relation' in s)
    return {'park':list(range(16,22)),'decode_steps':steps,'toffolis':toff,'verified_inputs':A.N,
            'method':'quadratic parity, constituent reconstruction, linear parity undo, sequential quadratic reconstruction'}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--attempts',type=int,default=20000);ap.add_argument('--output',type=Path,default=HERE/'address_sequential6.json');a=ap.parse_args()
    r=build(a.attempts);a.output.write_text(json.dumps(r,indent=2));print('Toffolis',r['toffolis'],[(s['relation']['target'],s['relation']['toffolis']) for s in r['decode_steps'] if 'relation' in s])
