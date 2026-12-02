#!/usr/bin/env python3
"""Delay L coefficients across both inner passes and park seven address bits.

All fits are exact Boolean identities on all256 coefficient addresses.
No polynomial coefficient, numerical rounding, or rotation is changed.
This generator is a new experiment and does not overwrite its base source.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,random,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['official/kickmix','round6_arithmetic','round4_root','radical_phase']]
import kickmix as km
import adaptive_family_base as G
import address_quadratic as Q
import address_joint as J
FULL=(1<<256)-1

def table_values(rows,lay):
    out={a:sum(((i>>a)&1)<<i for i in range(256))for a in range(8)}
    for base,words,width in [(100,lay['lows'],lay['LB']),(200,lay['bases'],lay['rh']),(300,lay['residual'],lay['rw']),
                             (500,[r['K2']for r in rows],lay['w2'])]:
        for j in range(width):out[base+j]=sum(((v>>j)&1)<<i for i,v in enumerate(words))
    return out

def fit(values,targets,eligible,name):
    selected={q:values[q]for q in eligible+targets}
    old=G.H.ALL;G.H.ALL=selected
    try:
        for k in range(2,11):
            found=G.H.search(targets,omit=(),products=k,tries=24,seed=620000+k+sum(targets))
            if 'relations'in found:break
        else:raise ValueError(('No exact small-product decoder',name))
    finally:G.H.ALL=old
    basis={};Q.add(basis,FULL,0);variables=[]
    for q in eligible:
        rem,_=Q.add(basis,values[q],0)
        if rem:variables.append(q)
    # H.search may use dependent input names; translate every parity through
    # an independent affine basis before shared alternating-matrix factoring.
    n=len(variables);lin={};Q.add(lin,FULL,1<<n)
    for j,q in enumerate(variables):Q.add(lin,values[q],1<<j)
    def parity(keys):
        v=0
        for q in keys:v^=FULL if q==-1 else values[q]
        return v
    mats=[]
    for rel in found['relations']:
        mat=[0]*n
        for left,right in rel['products']:
            rem,u=Q.reduce(lin,parity(left));assert not rem
            rem,v=Q.reduce(lin,parity(right));assert not rem
            wr=J.wedge(u&((1<<n)-1),v&((1<<n)-1),n)
            mat=[a^b for a,b in zip(mat,wr)]
        mats.append(mat)
    best=None
    for trial in range(3):
        products=J.shared_factor(mats,n,random.Random(621330+trial),wide=False)
        if best is None or len(products)<len(best):best=products
    def names(mask):return [q for j,q in enumerate(variables)if mask>>j&1]
    joint=[dict(left=names(u),right=names(v),targets=[targets[t]for t in affected])for u,v,affected in best]
    affine=[]
    for t in targets:
        value=values[t]
        for p in joint:
            if t in p['targets']:value^=parity(p['left'])&parity(p['right'])
        rem,coeff=Q.reduce(lin,value);assert not rem,(name,t)
        affine.append(dict(target=t,linear=names(coeff),constant=bool(coeff>>n&1)))
    cert=dict(name=name,targets=targets,eligible=eligible,variables=variables,
      joint_products=joint,affine=affine,toffolis=len(joint),independent_toffolis=sum(r['toffolis']for r in found['relations']),
      verified_addresses=256,truth_table_sha256=hashlib.sha256(json.dumps({q:hex(values[q])for q in sorted(selected)},sort_keys=True).encode()).hexdigest())
    print('DECODER',name,'products',len(joint),'independent',cert['independent_toffolis'],flush=True)
    return cert

def emit(b,cert,mapping):
    for p in cert['joint_products']:
        target=mapping[p['targets'][0]];rest=[mapping[q]for q in p['targets'][1:]]
        for q in rest:b.cx(target,q)
        G.parity_product(b,target,p['left'],p['right'],mapping)
        for q in reversed(rest):b.cx(target,q)
    for r in cert['affine']:
        target=mapping[r['target']]
        if r['constant']:b.x(target)
        for q in r['linear']:b.cx(mapping[q],target)

def build(data,lay,omitted,certificates,park,late_address=False):
    rows=G.expand(data);f2,f1,fy,gy=data['config'];drop=set(data['drop'])
    b=km.CircuitBuilder();x=b.create_quantum_register(22,name='x')
    with b.mark('normalize'):flags=G.normalize(b,x)
    address=km.array(list(x[14:21])+[x[21]]);delayed=[]
    def demolish(reg,table):
        ms=G.D.demolish(b,reg);delayed.append((table,ms,len(reg)));b.free(reg)
    def add(a,t,cin=None,sub=False):G.A.folded_gadd(b,a,t,cin,sub)
    def rowpass(source,target,fs,ft,inverse,indices):
        seq=list(indices)
        if inverse:seq.reverse()
        for i in seq:
            sh=fs+22-i-ft
            if sh>len(source):continue
            if sh>=0:a=source[sh:];t=target;cin=source[sh-1]if sh else None
            else:a=source;t=target[-sh:];cin=None
            if not len(a)and cin is None:continue
            b.cx(x[i],t);add(a,t,cin,sub=inverse);b.cx(x[i],t)
    def phase(reg,bit):G.phase_fused(b,reg,flags,bit-fy-10)
    r=b.alloc_qubits(lay['rw']);rh=b.alloc_qubits(lay['rh'])if lay['rh']else km.array([])
    keep=[j for j in range(lay['LB'])if j not in omitted]
    lr=b.alloc_qubits(len(keep));lowmap=dict(zip(keep,lr));high=b.alloc_qubits(lay['highw'])
    retained=[sum(((v>>j)&1)<<k for k,j in enumerate(keep))for v in lay['lows']]
    omitted_table=[sum(((v>>j)&1)<<k for k,j in enumerate(omitted))for v in lay['lows']]
    rtab=G.pack([lay['residual'],lay['bases']],[lay['rw'],lay['rh']])if lay['rh']else lay['residual']
    rreg=km.array(list(r)+list(rh));ctab=[q['K2']for q in rows]
    with b.mark('primary_qrom'):
        lookup=G.sparse_lookup(b,G.pack([rtab,retained,lay['highs']],[len(rreg),len(lr),len(high)]),address,
            km.array(list(rreg)+list(lr)+list(high)))
    with b.mark('high_phase'):phase(high,lay['S']);demolish(high,lay['highs'])
    curve=b.alloc_qubits(lay['w2'])
    def mapping():return {j:address[j]for j in range(8)}|{100+j:q for j,q in lowmap.items()}|{200+j:q for j,q in enumerate(rh)}|{300+j:q for j,q in enumerate(r)}|{500+j:q for j,q in enumerate(curve)}
    with b.mark('curvature_forward'):emit(b,certificates['curvature_forward'if late_address else'curvature'],mapping())
    parked=km.array(list(address)[1:])if park else km.array([])
    park_outcome=G.D.demolish(b,parked)if park else []
    inner=[i for i in reversed(range(15))if i not in drop]
    with b.mark('inner_forward'):rowpass(curve,r,f2,f1,False,inner)
    late=b.alloc_qubits(len(omitted));lowmap.update(zip(omitted,late))
    with b.mark('late_lword'):emit(b,certificates['late_lword'],mapping())
    saved=G.D.demolish(b,curve);b.free(curve)
    if lay['rh']:
        with b.mark('derivative_high_forward'):add(r[lay['block']:],rh)
    low=km.array([lowmap[j]for j in range(lay['LB'])]);deriv=km.array(list(r[:lay['block']])+list(rh))if lay['rh']else r
    saves=[]
    with b.mark('outer_forward'):
        for j,p in enumerate(lay['plan']):
            if j:
                carry=b.alloc_qubits(2);b.x(carry[0]);active=km.array(list(low[:p['k']])+list(carry));saves.append((p,carry))
            else:active=low
            rowpass(deriv,active,f1,fy,False,p['rows'])
    min_k=min(p['k']for p,ca in saves);terms={p['k']+j-min_k:q for p,ca in saves for j,q in enumerate(ca)}
    assert len(terms)==2*len(saves)
    with b.mark('carry_merge'):G.CS.sparse_add(b,terms,low[min_k:])
    with b.mark('low_phase'):phase(low[gy:],gy)
    with b.mark('carry_unmerge'):G.CS.sparse_add(b,terms,low[min_k:],sub=True)
    with b.mark('outer_reverse'):
        for p,carry in reversed(saves):
            active=km.array(list(low[:p['k']])+list(carry));rowpass(deriv,active,f1,fy,True,p['rows']);b.x(carry[0]);b.free(carry)
        rowpass(deriv,low,f1,fy,True,lay['plan'][0]['rows'])
    if lay['rh']:
        with b.mark('derivative_high_reverse'):add(r[lay['block']:],rh,sub=True)
    if park and not late_address:
        with b.mark('address_restore'):
            emit(b,certificates['address'],mapping())
            for q,m in zip(parked,park_outcome):b.push_condition(m);b.z(q);b.pop_condition();b.free(m)
    curve=b.alloc_qubits(lay['w2'])
    with b.mark('curvature_restore'):
        emit(b,certificates['curvature_restore'if late_address else'curvature'],mapping())
        for q,m in zip(curve,saved):b.push_condition(m);b.z(q);b.pop_condition();b.free(m)
    # The late outputs are table functions. Their random HMR phases join the
    # existing final lookup repair; no second L reconstruction is required.
    demolish(late,omitted_table)
    with b.mark('inner_reverse'):rowpass(curve,r,f2,f1,True,inner)
    if park and late_address:
        with b.mark('address_restore'):
            emit(b,certificates['address'],mapping())
            for q,m in zip(parked,park_outcome):b.push_condition(m);b.z(q);b.pop_condition();b.free(m)
    demolish(curve,ctab);demolish(lr,retained);demolish(rreg,rtab)
    with b.mark('joint_lookup_phase_repair'):
        G.D.repair(b,address,G.pack([t for t,m,w in delayed],[w for t,m,w in delayed]),[q for t,m,w in delayed for q in m],low_bits=4,anf=True)
    with b.mark('unnormalize'):G.unnormalize(b,x,flags)
    c=b.finish_circuit();s=c.operation_statistics()
    return c,dict(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),
       omitted_lword_bits=omitted,address_bits_parked=7 if park else 0,late_address_restore=late_address,group=lay['group'],primary_lookup=lookup,
       decoder_toffolis={k:v['toffolis']for k,v in certificates.items()},numeric_certificate=data['exact'])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('table',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--omit',type=int,nargs='+',default=list(range(14,22)));p.add_argument('--park-address',action='store_true')
    p.add_argument('--late-address',action='store_true')
    p.add_argument('--group',type=int,default=3);a=p.parse_args();data=json.loads(a.table.read_text());lay=G.layout(data,a.group,True)
    omitted=sorted(a.omit);assert omitted and all(0<=j<lay['LB']for j in omitted)
    keep=[100+j for j in range(lay['LB'])if j not in omitted];rh=[200+j for j in range(lay['rh'])];curv=[500+j for j in range(lay['w2'])]
    values=table_values(G.expand(data),lay);certpath=a.output.with_suffix('.certificates.json')
    if certpath.exists():certificates=json.loads(certpath.read_text())
    else:
        if a.late_address:
            residual=[300+j for j in range(lay['rw'])]
            certificates={'curvature_forward':fit(values,curv,list(range(8))+keep+rh+residual,'curvature_forward'),
                'curvature_restore':fit(values,curv,[0]+list(range(100,100+lay['LB']))+rh,'curvature_restore'),
                'late_lword':fit(values,[100+j for j in omitted],keep+rh+curv,'late_lword'),
                'address':fit(values,list(range(1,8)),[0]+keep+rh+residual+curv,'address')}
        else:
            certificates={'curvature':fit(values,curv,list(range(8))+keep+rh,'curvature'),
              'late_lword':fit(values,[100+j for j in omitted],keep+rh+curv+([]if a.park_address else list(range(8))),'late_lword')}
            if a.park_address:certificates['address']=fit(values,list(range(1,8)),[0]+list(range(100,100+lay['LB']))+rh,'address')
        certpath.write_text(json.dumps(certificates,indent=2)+'\n')
    circuit,report=build(data,lay,omitted,certificates,a.park_address,a.late_address)
    a.output.with_suffix('.kmx').write_text(str(circuit));circuit.to_file(a.output.with_suffix('.kmb'),format='kmb')
    report.update(source_table_sha256=hashlib.sha256(a.table.read_bytes()).hexdigest(),
      generator_base_sha256=hashlib.sha256(Path(G.__file__).read_bytes()).hexdigest(),
      circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.build.json').write_text(json.dumps(report,indent=2)+'\n');print('BUILT',json.dumps(report),flush=True)

if __name__=='__main__':main()
