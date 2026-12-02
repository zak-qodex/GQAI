#!/usr/bin/env python3
"""Executable exact triangular outer-product component and bounded pebbling.

This is an architecture probe, NOT a submission.  It constructs the exact
integer U = sum_i d_i round(R / 2**(13-i)) using diagonal partial products,
compresses each column to two rows, adds those rows to an accumulator, and
uncomputes the network.  Its signed-digit equivalent is 2*U-2*R+(R>>13).

Garbage with a small explicit algebraic-normal form may be HMR-erased as soon
as a 3:2 compressor retires it.  Its outcome is uniformly random; only phase
repairs depend on that outcome.  The same value is recomputed when reversing
the compressor.  Resource reports include BOTH operations.
"""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from fractions import Fraction
import argparse, hashlib, json, re, sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'official/kickmix'),str(ROOT/'radical_newton')]
import kickmix as km
from signed_digit_helpers import folded_gadd

DB=14
RW=18
LW=21
LIMIT=256

def pxor(*args):
    if any(a is None for a in args):return None
    out=set()
    for a in args:out.symmetric_difference_update(a)
    return out if len(out)<=LIMIT else None

def pmul(a,b):
    if a is None or b is None or len(a)*len(b)>LIMIT*4:return None
    out=set()
    for x in a:
        for y in b:
            m=x|y
            if m in out:out.remove(m)
            else:out.add(m)
    return out if len(out)<=LIMIT else None

def price(p):
    if p is None:return 10**12
    return sum(max(0,m.bit_count()-1) for m in p)

@dataclass
class Value:
    q: object
    poly: object

class Network:
    def __init__(self,b,inputs,erase_budget):
        self.b=b;self.inputs=list(inputs);self.erase_budget=erase_budget
        self.history=[];self.eager=[];self.num_products=0;self.num_compress=0
    def mono(self,mask,target=None,phase=False):
        b=self.b;args=[self.inputs[i]for i in range(len(self.inputs))if mask>>i&1]
        if not args:
            if target is not None:b.x(target)
            elif phase:b.neg()
            return
        if len(args)==1:
            if target is not None:b.cx(args[0],target)
            elif phase:b.z(args[0])
            return
        if phase and len(args)==2:b.cz(*args);return
        chain=[]
        for i in range(1,len(args)-(1 if phase else 0)):
            a=args[0]if i==1 else chain[-1][2];c=args[i]
            if i==len(args)-1 and target is not None:b.ccx(a,c,target);break
            q=b.alloc_qubits(1)[0];b.init_and(a,c,q);chain.append((a,c,q))
        if phase:b.cz(chain[-1][2],args[-1])
        for a,c,q in reversed(chain):b.del_and(a,c,q);b.free(q)
    def erase(self,v):
        assert v.poly is not None
        b=self.b;m=b.alloc_bits(1)[0];b.hmr(v.q,m);b.free(v.q)
        b.push_condition(m)
        for term in sorted(v.poly):self.mono(term,phase=True)
        b.pop_condition();b.free(m);v.q=None
    def restore(self,v):
        assert v.q is None
        v.q=self.b.alloc_qubits(1)[0]
        for term in sorted(v.poly):self.mono(term,target=v.q)
    def product(self,i,j):
        q=self.b.alloc_qubits(1)[0];self.b.init_and(self.inputs[i],self.inputs[DB+j],q)
        v=Value(q,{(1<<i)|(1<<(DB+j))})
        self.history.append(('product',v,i,j));self.num_products+=1
        return v
    def compress(self,a,b,c):
        # Preserve a,b; put XOR in c and majority in a fresh carry.
        z=self.b;t=z.alloc_qubits(1)[0];old=c.poly
        carry=pxor(pmul(a.poly,b.poly),pmul(a.poly,c.poly),pmul(b.poly,c.poly))
        z.cx(c.q,a.q);z.cx(c.q,b.q);z.init_and(a.q,b.q,t);z.cx(c.q,t)
        z.cx(c.q,b.q);z.cx(c.q,a.q);z.cx(a.q,c.q);z.cx(b.q,c.q)
        c.poly=pxor(a.poly,b.poly,c.poly);v=Value(t,carry)
        erased=[]
        for u in [a,b]:
            if price(u.poly)<=self.erase_budget:
                erased.append(u);self.eager.append(dict(recompute_toffolis=price(u.poly),
                    phase_toffolis=sum(max(0,x.bit_count()-2)for x in u.poly),terms=len(u.poly)))
                self.erase(u)
        self.history.append(('compress',a,b,c,v,old,erased));self.num_compress+=1
        return c,v
    def undo(self):
        z=self.b
        for record in reversed(self.history):
            if record[0]=='product':
                _,v,i,j=record
                z.del_and(self.inputs[i],self.inputs[DB+j],v.q);z.free(v.q);v.q=None
                continue
            _,a,b,c,t,old,erased=record
            for v in erased:self.restore(v)
            z.cx(b.q,c.q);z.cx(a.q,c.q)
            z.cx(c.q,a.q);z.cx(c.q,b.q);z.cx(c.q,t.q)
            z.del_and(a.q,b.q,t.q);z.free(t.q);t.q=None
            z.cx(c.q,b.q);z.cx(c.q,a.q);c.poly=old

def build(budget):
    b=km.CircuitBuilder();d=b.create_quantum_register(DB,name='delta')
    r=b.create_quantum_register(RW,name='derivative')
    l=b.create_quantum_register(LW,name='accumulator')
    net=Network(b,list(d)+list(r),budget)
    columns={};partials=[]
    for i in range(DB):
        for j in range(RW):
            k=i+j-13
            if k>=0:partials.append((k,i,j))
            elif k==-1:partials.append((0,i,j))
    for k in range(RW+2):
        col=columns.setdefault(k,[])
        for _,i,j in (v for v in partials if v[0]==k):col.append(net.product(i,j))
        while len(col)>2:
            # Retire the cheapest two ANFs; preserve a complex input as sum.
            col.sort(key=lambda v:price(v.poly))
            a,bv,c=col.pop(0),col.pop(0),col.pop()
            s,c=net.compress(a,bv,c);col.append(s);columns.setdefault(k+1,[]).append(c)
    highest=max(k for k,v in columns.items()if v)
    holes=[];rows=[]
    for which in range(2):
        row=[]
        for k in range(highest+1):
            if which<len(columns[k]):row.append(columns[k][which].q)
            else:
                q=b.alloc_qubits(1)[0];holes.append(q);row.append(q)
        rows.append(row)
    # Exact signed-digit update L <- L - Q, modulo 2**LW.
    folded_gadd(b,r,l[1:])
    folded_gadd(b,r[13:],l,sub=True)
    for row in rows:folded_gadd(b,row,l[1:],sub=True)
    for j,q in enumerate(l):b.z_pow(q,Fraction(2)**(j-35))
    for row in reversed(rows):folded_gadd(b,row,l[1:])
    folded_gadd(b,r[13:],l)
    folded_gadd(b,r,l[1:],sub=True)
    for q in holes:b.free(q)
    net.undo()
    c=b.finish_circuit();s=c.operation_statistics()
    report=dict(architecture='exact triangular product with reversible 3:2 compressors',
      erase_budget=budget,delta_bits=DB,derivative_bits=RW,accumulator_bits=LW,
      Q=c.num_qubits,inputs=DB+RW+LW,extra_workspace=c.num_qubits-DB-RW-LW,
      static_toffolis=s.num_toffoli_like,T=s.num_t_like,
      fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),
      partial_products=net.num_products,compressors=net.num_compress,
      eager_garbage=len(net.eager),
      eager_recompute_toffolis=sum(x['recompute_toffolis']for x in net.eager),
      eager_conditional_phase_toffolis=sum(x['phase_toffolis']for x in net.eager),
      full_submission=False,official_pass=False,
      limitation='Component uses the full 18-bit R and 21-bit accumulator; virtual-bit adaptation, legal-domain phase flags, coefficient/address lifetime and full integration are not claimed.')
    return c,report

def integer_check():
    r=np.arange(1<<RW,dtype=np.int64)
    fixed=sum((r>>s)+((r>>(s-1))&1)if s else r for s in range(DB))
    assert np.array_equal(fixed,2*r-(r>>13))
    rng=np.random.default_rng(260606)
    checked=0
    for _ in range(16):
        d=rng.integers(0,1<<DB,len(r),dtype=np.int64)
        q=np.zeros_like(r);u=np.zeros_like(r)
        for i in range(DB):
            s=13-i;a=(r>>s)+((r>>(s-1))&1)if s else r
            q+=(2*((d>>i)&1)-1)*a
            for j in range(RW):
                k=i+j-13
                if k>=-1:u+=(((d>>i)&1)*((r>>j)&1))<<max(0,k)
        assert np.array_equal(q,2*u-2*r+(r>>13));checked+=len(r)
    return dict(all_derivative_words=1<<RW,mixed_derivative_delta_pairs=checked,
      exact_identity='sum_s round(R/2^s)=2R-(R>>13); Q=2U-2R+(R>>13)',status='PASS')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--budget',type=int,nargs='+',default=[-1,1,4,12])
    p.add_argument('--output',type=Path,default=Path(__file__).resolve().parent/'triangular')
    args=p.parse_args();args.output.parent.mkdir(parents=True,exist_ok=True)
    integer=integer_check();reports=[]
    for budget in args.budget:
        c,r=build(budget);prefix=Path(str(args.output)+'_'+str(budget).replace('-','m'))
        c.to_file(prefix.with_suffix('.kmb'),format='kmb')
        prefix.with_suffix('.kmx').write_text(str(c))
        r['circuit_sha256']=hashlib.sha256(prefix.with_suffix('.kmb').read_bytes()).hexdigest()
        r['integer_certificate']=integer
        prefix.with_suffix('.json').write_text(json.dumps(r,indent=2)+'\n');reports.append(r)
        print(json.dumps(r),flush=True)
    args.output.with_suffix('.summary.json').write_text(json.dumps(reports,indent=2)+'\n')

if __name__=='__main__':main()
