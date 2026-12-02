"""Actual direct-phase Horner experiment, with small popcount compression.

The outer multiplier and output accumulator are absent.  Its weighted Boolean
partial products are phased directly, in groups of at most seven.  A group of
seven equal-weight products compresses to three phased wires with four ANDs.
The derivative is cyclically shifted in place; separate wrapped-bit terms
restore the weight of overflow without allocating a ten-bit extension word.

This is an isolated experiment.  Resource counts and verifier results decide
whether it is useful; it never overwrites a verified circuit.
"""
from pathlib import Path
from fractions import Fraction
import argparse,json,sys
import kickmix as km

HERE=Path(__file__).resolve().parent
PUBLIC=Path('/workspace/scratch/b26f077034c5/invsqrt_work/public_modules')
sys.path.insert(0,str(PUBLIC))
sys.path.insert(0,str(HERE.parent/'radical_newton'))
import signed_digit_lab as A
from phase_fused import phase_fused,normalize,unnormalize

def phase_product_group(b,pairs,exponent,sign=-1):
    """Phase sum(a*b) * sign * 2**exponent; exact, measured erasure."""
    raw=b.alloc_qubits(len(pairs)); buckets={0:[]}; history=[]; carries=[]
    for q,(a,c) in zip(raw,pairs):
        b.init_and(a,c,q);buckets[0].append(q)
    w=0
    while w in buckets:
        bucket=buckets[w]
        while len(bucket)>=3:
            a,c,d=(bucket.pop() for _ in range(3))
            t=b.alloc_qubits(1)[0];carries.append(t)
            # Majority in t, XOR sum in d; a,c retain reversible garbage.
            b.cx(d,a);b.cx(d,c);b.init_and(a,c,t);b.cx(d,t)
            b.cx(a,d);b.cx(c,d)
            history.append((a,c,d,t))
            bucket.append(d);buckets.setdefault(w+1,[]).append(t)
        w+=1
    nrot=0
    for w,qs in buckets.items():
        for q in qs:
            b.z_pow(q,sign*Fraction(2)**(exponent+w+1));nrot+=1
    for a,c,d,t in reversed(history):
        b.cx(c,d);b.cx(a,d);b.cx(d,t);b.del_and(a,c,t)
        b.cx(d,c);b.cx(d,a)
    for q,(a,c) in reversed(list(zip(raw,pairs))):b.del_and(a,c,q)
    for q in carries:b.free(q)
    b.free(raw)
    return nrot,len(history)

def build(data,group=7,cut=None):
    pars=data['config'];f2,f1,f0=(pars[k] for k in ('f2','f1','f0'))
    cfg=A.Cfg(f2,f1,f0,0,pars.get('drop2',[]));rows=data['rows']
    wr=max(int(x[4]).bit_length() for x in data['detail'])
    wc=max(row[0] for row in rows).bit_length()
    b=km.CircuitBuilder();x=b.create_quantum_register(22,name='x')
    flags=normalize(b,x);addr=km.array(list(x[14:21])+[x[21]])
    c0width=max(row[2] for row in rows).bit_length()
    c0=b.alloc_qubits(c0width);table0=[row[2] for row in rows]
    b.init_lookup(table=table0,address=addr,target=c0)
    phase_fused(b,c0,flags,-f0-10)
    b.del_lookup(table=table0,address=addr,target=c0);b.free(c0)
    r=b.alloc_qubits(wr);c=b.alloc_qubits(wc)
    table=[row[1]|(row[0]<<wr) for row in rows]
    work=km.array(list(r)+list(c))
    b.init_lookup(table=table,address=addr,target=work)
    def inner(inverse):
        seq=cfg.rrow_list();seq=seq[::-1] if inverse else seq
        for i in seq:
            sh=cfg.sh2[i]
            if sh>=0:a=c[sh:];t=r;cin=c[sh-1] if sh else None
            else:a=c;t=r[-sh:];cin=None
            b.cx(x[i],t);A.folded_gadd(b,a,t,cin,sub=inverse);b.cx(x[i],t)
    inner(False)
    for f,d in zip(flags,(1,2,4,8)):b.left_rotate(r,d,control=f)
    columns={}
    for i in range(wr):
        for j in range(14):
            e=i+j-f1-31
            if cut is None or e>=cut:columns.setdefault(i+j,[]).append((r[i],x[j]))
    comp_rot=comp_ands=products=0
    for w,pairs in sorted(columns.items()):
        for start in range(0,len(pairs),group):
            part=pairs[start:start+group]
            rot,ands=phase_product_group(b,part,w-f1-31)
            comp_rot+=rot;comp_ands+=ands;products+=len(part)
    # Cyclic overflow: R*2**s = rot(R,s) +(2**wr-1)*low_s(rot(R,s)).
    # Only i<6 can matter: delta[j]=0 whenever j<2s, and j<=13.
    wrap=b.alloc_qubits(1)[0];masked=b.alloc_qubits(1)[0];p=b.alloc_qubits(1)[0]
    wrap_rot=0
    for i in range(min(6,wr)):
        tt=[int(s>i) for s in range(8)]
        b.init_lookup(table=tt,address=flags[:3],target=km.array([wrap]))
        b.init_and(wrap,r[i],masked)
        for j in range(2*(i+1),14):
            b.init_and(masked,x[j],p)
            angle=-((1<<wr)-1)*Fraction(2)**(i+j-f1-30)
            b.z_pow(p,angle);b.del_and(masked,x[j],p);wrap_rot+=1
        b.del_and(wrap,r[i],masked)
        b.del_lookup(table=tt,address=flags[:3],target=km.array([wrap]))
    b.free(p);b.free(masked);b.free(wrap)
    for f,d in reversed(list(zip(flags,(1,2,4,8)))):b.right_rotate(r,d,control=f)
    inner(True)
    b.del_lookup(table=table,address=addr,target=work);b.free(work)
    unnormalize(b,x,flags)
    circuit=b.finish_circuit();stats=circuit.operation_statistics()
    return circuit,{'Q':circuit.num_qubits,'static_toffoli':stats.num_toffoli_like,
                    'fine_rotations':stats.num_z_pow(min_clifford_hierarchy_level=4),
                    'T':stats.num_t_like,'r_bits':wr,'curvature_bits':wc,
                    'outer_partial_products':products,'compression_ANDs':comp_ands,
                    'compressed_rotations':comp_rot,'wrapped_bit_rotations':wrap_rot,
                    'group_size':group,'cut':cut}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('tables',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--group',type=int,default=7);ap.add_argument('--cut',type=int)
    args=ap.parse_args();c,report=build(json.loads(args.tables.read_text()),args.group,args.cut)
    c.to_file(args.output,format='kmb');c.to_file(args.output.with_suffix('.kmx'),format='kmx')
    args.output.with_suffix('.build.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
