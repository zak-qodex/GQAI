"""Move three sparse high-weight low-phase bits into the early high phase.

The corrections are supported only on x<=63. They are synthesized as two-AND
gated quadratic functions of already-live coefficients, then HMR-erased with
Clifford-only corrections. All function identities use the complete legal domain.
"""
from pathlib import Path
import sys,json,os,hashlib,itertools
from fractions import Fraction
from decimal import Decimal,getcontext
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
B=ROOT/'source/baseline'
os.chdir(B);sys.path[:0]=[str(B/'qubit'),str(B/'round7_arithmetic'),str(ROOT/'compiler')]
import address_inplace_physical as I
from implicit_curvature import parity_product_gates,phase_parity_product
from park_sparse_pair63 import simulate
from partial_merge_probe import basis,solve,pack
P,km=I.P,I.km
getcontext().prec=100

def expr(q,wires):
    v=0
    for w in wires:v^=P.MASK if w==-1 else q[w]
    return v

def factor(q,target):
    mask=(1<<63)-1
    wires=[-1]+[j for j in range(14,60)if q[j] and j!=61]
    vals=[mask if j==-1 else q[j]&mask for j in wires]
    best=None;n=len(vals)
    candidates=[[w]for w in wires[1:]]
    candidates +=[list(v)for v in itertools.combinations(wires[1:],2)]
    for left in candidates:
        a=expr(q,left)&mask
        bs=basis(vals+[a&v for v in vals]);c=solve(bs,target&mask)
        if c is None:continue
        linear=[w for j,w in enumerate(wires)if c>>j&1]
        right=[w for j,w in enumerate(wires)if c>>(j+n)&1]
        if not right or right==[-1]:continue
        got=q[60]&(expr(q,linear)^(expr(q,left)&expr(q,right)))
        assert got==target
        metric=len(linear)+len(left)+len(right)
        if best is None or metric<best[0]:best=(metric,left,right,linear)
    assert best is not None,'No one-product masked quadratic found'
    return dict(left=best[1],right=best[2],linear=best[3],literal_count=best[0])

def load_tail_features(lines):
    # Re-extract these three Boolean functions from the frozen source on
    # every legal input; no cached numerical feature matrix is required.
    meta=json.loads((ROOT/'data/phase_features.json').read_text())
    ats={meta['lines_zero_based'][j]:j for j in (41,42,43)}
    q=I.full_at(lines,min(ats));features={}
    for i in range(min(ats),max(ats)+1):
        if i in ats:
            w=int(lines[i].split()[1][1:]);v=q[w]
            features[ats[i]]=np.unpackbits(np.frombuffer(v.to_bytes((P.N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:P.N]
        P.basis_step(q,lines[i])
    return features

def main():
    src=B.parent/'invsqrt.kmx';L=src.read_text().splitlines();F=load_tail_features(L)
    meta=json.loads((ROOT/'data/phase_features.json').read_text())
    fit=json.loads((ROOT/'data/partial_merge3_fit.json').read_text())
    q=I.full_at(L,17582)
    x=np.arange(1,P.N+1,dtype=np.uint32);t=21-np.floor(np.log2(x)).astype(np.uint32);e=t//2
    addr=(((x<<t)>>14)&127)|((t&1)<<7)
    H=np.array(json.loads((ROOT/'data/high_table.json').read_text())['values'],dtype=np.uint64)[addr]+128
    U=H<<e.astype(np.uint64);V=U.copy()
    for j in fit['removed']:V+=F[j].astype(np.uint64)<<(j-33)
    corrections={};cert=[]
    for j in range(15):
        target=pack(((U^V)>>j)&1)
        if not target:continue
        f=factor(q,target);corrections[j]=f;cert.append(dict(high_phase_index=j,target_popcount=target.bit_count(),target_max_input=target.bit_length(),**f))
        print('FACTOR',cert[-1],flush=True)
    assert set(corrections)=={8,9,10,11}
    startconst=L.index('X q61',17640);endconst=L.index('X q61',startconst+1)
    assert startconst==17644 and endconst==17701,(startconst,endconst)
    fresh=600;replacement={};removed=set(fit['removed'])
    for j,at in enumerate(meta['lines_zero_based']):
        if j in removed:replacement[at]=[];continue
        a=Fraction(meta['angles_turns'][j])+Fraction(int(round(fit['delta_scaled'][j]*2**24)),1<<64)
        parts=L[at].split();parts[2]=format(Decimal(2*a.numerator)/Decimal(a.denominator),'f');rot=' '.join(parts)
        if j not in corrections:replacement[at]=[rot];continue
        f=corrections[j];out=int(parts[1][1:]);tmp=61;assert out==62
        assert L[at+1].startswith('HMR q62 ');oldbit=L[at+1].split()[2]
        prep=parity_product_gates(tmp,f['left'],f['right'],f['linear'])
        clean=([f'X q{tmp}']if -1 in f['linear']else[])+[f'CX q{w} q{tmp}'for w in f['linear']if w!=-1]
        block=prep+[f'CCX q60 q{tmp} q{out}',rot,L[at+1],f'CZ q60 q{tmp} if {oldbit}']+clean
        block +=[f'HMR q{tmp} b{fresh}',f'PUSH_CONDITION if b{fresh}']+phase_parity_product(f['left'],f['right'],[])+['POP_CONDITION']
        replacement[at]=block;replacement[at+1]=[];fresh+=1
    candidate=[];high_changed=[]
    for i,l in enumerate(L):
        if i in (startconst,endconst):new=[]
        elif startconst<i<endconst and l.startswith('CX q61 '):new=['X '+l.split()[2]]
        elif startconst<i<endconst and 61 in I.B.qs(l):raise AssertionError(('Unexpected constant wire',i,l))
        else:new=replacement.get(i,[l])
        candidate+=new
        if 17582<=i<18018:high_changed+=new
    oldstate,oldphase=simulate(q,L[17582:18018]);newstate,newphase=simulate(q,high_changed)
    assert oldstate==newstate
    assert oldphase==newphase,(oldphase.keys(),newphase.keys())
    dst=ROOT/'compiler/partial_merge3';txt='\n'.join(candidate)+'\n';dst.with_suffix('.kmx').write_text(txt);c=km.Circuit(txt);c.to_file(dst.with_suffix('.kmb'),format='kmb');s=c.operation_statistics()
    report=dict(status='EXACT_FULL_DOMAIN_CORRECTION_PASS',full_domain_inputs=P.N,source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),sha256=hashlib.sha256(dst.with_suffix('.kmb').read_bytes()).hexdigest(),Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),corrections=cert,all_high_block_quantum_endpoints_equal=True,all_high_block_independent_measurement_phases_equal=True,official_full_verifier=False)
    dst.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':main()
