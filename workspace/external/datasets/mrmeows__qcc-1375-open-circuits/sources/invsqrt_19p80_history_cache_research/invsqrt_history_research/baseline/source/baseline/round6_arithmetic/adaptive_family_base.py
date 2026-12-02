#!/usr/bin/env python3
"""Emit a real adaptive quadratic circuit and exact address decoder.

The binary QROM stops at every constant subtree, so repeated coarse rows do
not pay for their unused low address bit.  The optional curvature decoder
uses exact parity products of the initial low coefficient and address.  Its
forward erasure is repaired only after exact reconstruction, before reverse
inner arithmetic.  Every measurement is X-basis and every conditional gate
is diagonal.
"""
from pathlib import Path
from types import SimpleNamespace
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_newton'),str(ROOT/'qubit')]
import kickmix as km
import signed_digit_helpers as A
import deferred_lookup as D
import carry_save as CS
from phase_fused import phase_fused,normalize,unnormalize
import highword_parity_products as H


def expand(data):
    rows=[None]*256
    for r in data['rows']:
        for h in ((0,1)if r['half']is None else(r['half'],)):
            rows[r['e']*128+2*r['group']+h]=r
    assert all(r is not None for r in rows)
    return rows


def layout(data,group=3,split=False):
    rows=expand(data);f2,f1,fy,gy=data['config']
    c=SimpleNamespace(f2=f2,f1=f1,fy=fy,gy=gy,db=15,addr=6)
    w2=max(r['K2']for r in rows).bit_length()
    rmax=max(max(r['K1'],r['Rrange'][1])for r in rows);w1=rmax.bit_length()
    plan=CS.plan(c,rmax,group=group);offset=sum(1<<p['k']for p in plan[1:])
    S=fy-8;lows=[];highs=[];LB=0
    for r in rows:
        low=(r['K0']-offset)%(1<<S)
        while low+offset-r['Qrange'][1]<0 or low<plan[0]['absmax']:low+=1<<S
        lows.append(low);highs.append((r['K0']-low-offset)>>S)
        LB=max(LB,low.bit_length(),(low+offset-r['Qrange'][0]).bit_length())
    assert min(highs)>=0
    if split:
        for block in range(1,w1+1):
            bases=[min(r['K1'],r['Rrange'][0])>>block for r in rows]
            if all(max(r['K1'],r['Rrange'][1])-(z<<block)<1<<(block+1)for r,z in zip(rows,bases)):break
        residual=[r['K1']-(z<<block)for r,z in zip(rows,bases)]
        rw=block+1;hw=max(1,w1-block)
    else:block=w1;rw=w1;hw=0;bases=[0]*256;residual=[r['K1']for r in rows]
    return dict(w1=w1,w2=w2,rw=rw,rh=hw,block=block,bases=bases,residual=residual,
                LB=LB,S=S,lows=lows,highs=highs,highw=max(highs).bit_length(),
                plan=plan,offset=offset,split=split,group=group)


def pack(arrays,widths):
    result=[]
    for row in zip(*arrays):
        word=0;pos=0
        for value,width in zip(row,widths):
            assert 0<=value<1<<width,(value,width)
            word|=int(value)<<pos;pos+=width
        result.append(word)
    return result


def sparse_lookup(b,table,address,target):
    """One random-outcome temporary AND per non-root branching node."""
    address=list(address);target=list(target);nodes=leaves=0
    def rec(vals,remaining,parent):
        nonlocal nodes,leaves
        if all(v==vals[0]for v in vals):
            leaves+=1
            for j,t in enumerate(target):
                if vals[0]>>j&1:
                    if parent is None:b.x(t)
                    else:b.cx(parent,t)
            return
        assert remaining
        bit=remaining[-1];half=len(vals)//2
        if parent is None:
            b.x(bit);rec(vals[:half],remaining[:-1],bit);b.x(bit)
            rec(vals[half:],remaining[:-1],bit)
        else:
            nodes+=1;q=b.alloc_qubits(1)[0]
            b.init_and(parent,bit,q);rec(vals[half:],remaining[:-1],q)
            b.cx(parent,q);rec(vals[:half],remaining[:-1],q);b.cx(parent,q)
            b.del_and(parent,bit,q);b.free(q)
    rec(table,address,None)
    return dict(leaves=leaves,toffolis=nodes)


def curvature_fit(rows,lay,path):
    values={a:sum(1<<i for i in range(256)if i>>a&1)for a in range(8)}
    for j in range(lay['LB']):values[100+j]=sum(((r>>j)&1)<<i for i,r in enumerate(lay['lows']))
    for j in range(lay['rh']):values[200+j]=sum(((r>>j)&1)<<i for i,r in enumerate(lay['bases']))
    targets=[]
    for j in range(lay['w2']):
        t=500+j;targets.append(t);values[t]=sum(((r['K2']>>j)&1)<<i for i,r in enumerate(rows))
    old=H.ALL;H.ALL=values
    try:
        for products in (3,4,5,6,7,8):
            found=H.search(targets,omit=(),products=products,tries=64,seed=6013300+products)
            if 'relations'in found:break
        else:raise ValueError('No exact bounded curvature decoder')
    finally:H.ALL=old
    found['input_truth_tables']={str(q):hex(v)for q,v in values.items()}
    path.write_text(json.dumps(found,indent=2)+'\n')
    return found


def parity_product(b,target,left,right,mapping):
    left=set(left);right=set(right)
    if not left or not right:return
    if left=={-1}:
        for q in right:b.x(target)if q==-1 else b.cx(mapping[q],target)
        return
    p1=min(left-{-1});v=right.copy()
    if p1 in v:v^=left^{p1}
    first=[('X',p1)]if-1 in left else[]
    first += [('CX',q,p1)for q in sorted(left-{-1,p1})]
    def apply(gates):
        for g in gates:
            if g[0]=='X':b.x(mapping[g[1]])
            else:b.cx(mapping[g[1]],mapping[g[2]])
    apply(first)
    others=v-{-1,p1}
    if not others:
        if ((-1 in v)+(p1 in v))%2:b.cx(mapping[p1],target)
    else:
        p2=min(others);second=[('X',p2)]if-1 in v else[]
        second += [('CX',q,p2)for q in sorted(v-{-1,p2})]
        apply(second);b.ccx(mapping[p1],mapping[p2],target);apply(reversed(second))
    apply(reversed(first))


def build(data,lay,curvature='retain',certificate=None):
    rows=expand(data);f2,f1,fy,gy=data['config'];drop=set(data['drop'])
    b=km.CircuitBuilder();x=b.create_quantum_register(22,name='x')
    with b.mark('normalize'):flags=normalize(b,x)
    address=km.array(list(x[14:21])+[x[21]]);delayed=[]
    def demolish(reg,table):
        ms=D.demolish(b,reg);delayed.append((table,ms,len(reg)));b.free(reg)
    def add(a,t,cin=None,sub=False):A.folded_gadd(b,a,t,cin,sub)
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
    def phase(reg,bit):phase_fused(b,reg,flags,bit-fy-10)
    r=b.alloc_qubits(lay['rw']);rh=b.alloc_qubits(lay['rh'])if lay['rh']else km.array([])
    low=b.alloc_qubits(lay['LB']);high=b.alloc_qubits(lay['highw'])
    rtab=pack([lay['residual'],lay['bases']],[lay['rw'],lay['rh']])if lay['rh']else lay['residual']
    rreg=km.array(list(r)+list(rh));ctab=[q['K2']for q in rows]
    primary_arrays=[rtab,lay['lows'],lay['highs']];primary_widths=[len(rreg),len(low),len(high)]
    primary_regs=[rreg,low,high];curve=None
    if curvature=='retain':
        curve=b.alloc_qubits(lay['w2']);primary_arrays.append(ctab);primary_widths.append(len(curve));primary_regs.append(curve)
    with b.mark('primary_qrom'):
        lookup_report=sparse_lookup(b,pack(primary_arrays,primary_widths),address,km.array([q for r0 in primary_regs for q in r0]))
    with b.mark('high_phase'):phase(high,lay['S']);demolish(high,lay['highs'])
    def decode_curve():
        mapping={j:address[j]for j in range(8)}|{100+j:q for j,q in enumerate(low)}|{200+j:q for j,q in enumerate(rh)}
        for rel in certificate['relations']:
            target=curve[rel['target']-500]
            for left,right in rel['products']:parity_product(b,target,left,right,mapping)
            for q in rel['linear']:b.x(target)if q==-1 else b.cx(mapping[q],target)
    if curvature!='retain':
        curve=b.alloc_qubits(lay['w2'])
        with b.mark('curvature_forward'):
            if curvature=='implicit':decode_curve()
            else:sparse_lookup(b,ctab,address,curve)
    inner=[i for i in reversed(range(15))if i not in drop]
    with b.mark('inner_forward'):
        rowpass(curve,r,f2,f1,False,inner)
        if lay['rh']:add(r[lay['block']:],rh)
    saved=None
    if curvature!='retain':saved=D.demolish(b,curve);b.free(curve)
    deriv=km.array(list(r[:lay['block']])+list(rh))if lay['rh']else r
    saves=[]
    with b.mark('outer_forward'):
        for j,p in enumerate(lay['plan']):
            if j:
                carry=b.alloc_qubits(2);b.x(carry[0]);active=km.array(list(low[:p['k']])+list(carry));saves.append((p,carry))
            else:active=low
            rowpass(deriv,active,f1,fy,False,p['rows'])
    min_k=min(p['k']for p,ca in saves)
    terms={p['k']+j-min_k:q for p,ca in saves for j,q in enumerate(ca)}
    assert len(terms)==2*len(saves)
    with b.mark('carry_merge'):CS.sparse_add(b,terms,low[min_k:])
    with b.mark('low_phase'):phase(low[gy:],gy)
    with b.mark('carry_unmerge'):CS.sparse_add(b,terms,low[min_k:],sub=True)
    with b.mark('outer_reverse'):
        for p,carry in reversed(saves):
            active=km.array(list(low[:p['k']])+list(carry));rowpass(deriv,active,f1,fy,True,p['rows']);b.x(carry[0]);b.free(carry)
        rowpass(deriv,low,f1,fy,True,lay['plan'][0]['rows'])
    if lay['rh']:
        with b.mark('derivative_high_reverse'):add(r[lay['block']:],rh,sub=True)
    if curvature!='retain':
        curve=b.alloc_qubits(lay['w2'])
        with b.mark('curvature_restore'):
            if curvature=='implicit':decode_curve()
            else:sparse_lookup(b,ctab,address,curve)
            for q,m in zip(curve,saved):b.push_condition(m);b.z(q);b.pop_condition();b.free(m)
    with b.mark('inner_reverse'):
        rowpass(curve,r,f2,f1,True,inner)
    demolish(curve,ctab);demolish(low,lay['lows']);demolish(rreg,rtab)
    with b.mark('joint_lookup_phase_repair'):
        D.repair(b,address,pack([t for t,m,w in delayed],[w for t,m,w in delayed]),[q for t,m,w in delayed for q in m],low_bits=4,anf=True)
    with b.mark('unnormalize'):unnormalize(b,x,flags)
    circuit=b.finish_circuit();regions={};region=None
    for line in str(circuit).splitlines():
        if line.startswith('INFO_TAG "@enter:'):region=line.split(':',1)[1].rstrip('"');regions.setdefault(region,dict(toffoli=0,fine=0))
        elif line.startswith('INFO_TAG "@exit:'):region=None
        elif region and line.startswith(('CCX ','CCZ ','CSWAP ')):regions[region]['toffoli']+=1
        elif region and line.startswith('Z_POW '):regions[region]['fine']+=1
    st=circuit.operation_statistics()
    return circuit,dict(Q=circuit.num_qubits,static_toffoli=st.num_toffoli_like,T=st.num_t_like,
        fine=st.num_z_pow(min_clifford_hierarchy_level=4),regions=regions,primary_lookup=lookup_report,
        curvature=curvature,layout=lay,numeric_certificate=data.get('exact'))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('table',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--curvature',choices=['retain','lookup','implicit'],default='implicit');p.add_argument('--split-derivative',action='store_true')
    p.add_argument('--group',type=int,default=3);a=p.parse_args();data=json.loads(a.table.read_text())
    assert data['exact']['failing_inputs']==0
    lay=layout(data,a.group,a.split_derivative);cert=None
    if a.curvature=='implicit':
        path=a.output.with_suffix('.curvature.json')
        cert=json.loads(path.read_text())if path.exists()else curvature_fit(expand(data),lay,path)
    circuit,report=build(data,lay,a.curvature,cert)
    circuit.to_file(a.output,format='kmb');circuit.to_file(a.output.with_suffix('.kmx'),format='kmx')
    a.output.with_suffix('.build.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items()if k!='layout'},indent=2),flush=True)
    print('LAYOUT',{k:v for k,v in lay.items()if k not in ['lows','highs','bases','residual']},flush=True)


if __name__=='__main__':main()
