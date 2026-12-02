#!/usr/bin/env python3
"""Normalize through conditional index reflections instead of barrel swaps.

For an m-bit rotation t, use reflections F_(2**j)(i)=2**j-i mod n,
controlled by transitions t[j-1] XOR t[j], with t[-1]=t[m]=0.
The signed transition sum telescopes to t. Even/odd input lanes each
have length eleven; the existing four flags specify their rotation.
Every omitted or unconditionalized swap is certified on all legal x.
"""
from pathlib import Path
import argparse, hashlib, json, re
import numpy as np

N=3133452
QRE=re.compile(r'\bq(\d+)\b')

def initial(nq):
    xs=np.arange(1,N+1,dtype=np.uint32)
    q=[0]*nq
    for j in range(22):
        q[j]=int.from_bytes(np.packbits(((xs>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
    return q

def simulate(lines,q):
    full=(1<<N)-1;stack=[]
    for line in lines:
        p=line.split();op=p[0] if p else '';a=list(map(int,QRE.findall(line)))
        if op=='PUSH_CONDITION':stack.append(q[:])
        elif op=='POP_CONDITION':assert q==stack.pop()
        elif op=='X':q[a[0]]^=full
        elif op=='CX':q[a[1]]^=q[a[0]]
        elif op=='CCX':q[a[2]]^=q[a[0]]&q[a[1]]
        elif op=='SWAP':q[a[0]],q[a[1]]=q[a[1]],q[a[0]]
        elif op=='CSWAP':
            c,u,v=a;d=q[c]&(q[u]^q[v]);q[u]^=d;q[v]^=d
        elif op=='R':assert q[a[0]]==0
        elif op=='HMR':q[a[0]]=0
    assert not stack
    return q

def emit_reflections(flags,q,*,inverse=False,prune=True,mask=0,axis=1,reverse=False,lanes=(0,1)):
    out=[];report=[]
    direction=-1 if inverse else 1
    weights=[direction*(-1 if mask>>j&1 else 1)*2**j for j in range(4)]
    if reverse:weights=[-w for w in weights]
    axes=[axis]
    for w in weights:axes.append(axes[-1]+w)
    stages=range(4,-1,-1) if reverse else range(5)
    for j in stages:
        if j==0:c=flags[0];toggle=None
        elif j==4:c=flags[3];toggle=None
        else:c=flags[j];toggle=flags[j-1]
        if toggle is not None:
            out.append(f'CX q{toggle} q{c}');q[c]^=q[toggle]
        neg=((mask>>j)&1 if j<4 else 0)^((mask>>(j-1))&1 if j>0 else 0)
        if neg:out.append(f'X q{c}');q[c]^=(1<<N)-1
        pairs=[]
        for i in range(11):
            k=(axes[j]-i)%11
            if i>=k:continue
            for lane in lanes:
                u,v=2*i+lane,2*k+lane
                diff=q[u]^q[v];d=q[c]&diff
                kind='CSWAP'
                if prune and d==0:kind='skip'
                elif prune and d==diff:kind='SWAP'
                if kind=='CSWAP':out.append(f'CSWAP q{c} q{u} q{v}')
                elif kind=='SWAP':out.append(f'SWAP q{u} q{v}')
                q[u]^=d;q[v]^=d;pairs.append(dict(u=u,v=v,kind=kind))
        if neg:out.append(f'X q{c}');q[c]^=(1<<N)-1
        if toggle is not None:
            out.append(f'CX q{toggle} q{c}');q[c]^=q[toggle]
        report.append(dict(stage=j,axis=axes[j],control=c,pairs=pairs))
    # The complemented digit expansion adds this fixed rotation. It uses
    # only unconditional SWAP gates, which are Clifford in the score.
    rot=(direction*mask)%11
    if rot:
        perm=list(range(11))
        for lane in lanes:
            current=list(range(11))
            desired=[(i-rot)%11 for i in range(11)]
            for i in range(11):
                if current[i]==desired[i]:continue
                j=current.index(desired[i]);u,v=2*i+lane,2*j+lane
                out.append(f'SWAP q{u} q{v}');q[u],q[v]=q[v],q[u]
                current[i],current[j]=current[j],current[i]
    return out,report

def transform(L):
    nq=1+max(map(int,QRE.findall('\n'.join(L))))
    start=next(i for i,l in enumerate(L) if l.startswith('CSWAP '))
    end=start
    while L[end].startswith('CSWAP '):end+=1
    old=L[start:end]
    flags=[]
    for shift in [2,4,8,16]:
        hit=[list(map(int,QRE.findall(l)))[0] for l in old if list(map(int,QRE.findall(l)))[1:]==[0,shift]]
        assert len(hit)==1,(shift,hit);flags.append(hit[0])
    before=simulate(L[:start],initial(nq))
    expected=simulate(old,before[:])
    replacement=[];parameters=[];stages=[]
    for lane in range(2):
        best=None;expected_lane=before[:]
        for j in range(lane,22,2):expected_lane[j]=expected[j]
        for mask in range(16):
            for axis in range(11):
                for reverse in [False,True]:
                    state=before[:]
                    candidate,ss=emit_reflections(flags,state,mask=mask,axis=axis,reverse=reverse,lanes=(lane,))
                    assert state==expected_lane,(mask,axis,reverse,'reflection changed normalized values')
                    metric=(sum(l.startswith('CSWAP ') for l in candidate),len(candidate))
                    if best is None or metric<best[0]:
                        best=(metric,candidate,ss,dict(lane=lane,mask=mask,axis=axis,reverse=reverse))
        metric,candidate,ss,params=best
        replacement+=candidate;stages+=ss;parameters.append(params)
    assert simulate(replacement,before[:])==expected
    result=L[:start]+replacement+L[end:]
    return result,dict(legal_inputs_certified=N,start=start,end=end,flags=flags,
        old_swaps=len(old),new_controlled_swaps=sum(l.startswith('CSWAP ') for l in replacement),
        new_uncontrolled_swaps=sum(l.startswith('SWAP ') for l in replacement),parameters=parameters,stages=stages)

def replace_tail_pair(L):
    """Merge mutually-exclusive shifts by 8 and 16 into a ternary router.

    Each three-word chain (a,b,c) has c=0 when either shift is taken and
    b=0 when the 16-shift is taken. Two swaps route it instead of three.
    The old 8-shift HMR commutes past the 16-shift and retains its existing
    joint phase repair. No measurements are added or dropped.
    """
    start=max(i for i,l in enumerate(L) if l.startswith('CSWAP ') and list(map(int,QRE.findall(l)))[1:]==[0,8])
    f8=int(QRE.findall(L[start])[0]);mid=start+14
    assert L[start:mid]==[f'CSWAP q{f8} q{i} q{i+8}' for i in range(14)]
    assert L[mid].startswith(f'HMR q{f8} ')
    f16=int(QRE.findall(L[mid+1])[0]);end=mid+8
    assert L[mid+1:mid+7]==[f'CSWAP q{f16} q{i} q{i+16}' for i in range(6)]
    assert L[mid+7].startswith(f'HMR q{f16} ')
    nq=1+max(map(int,QRE.findall('\n'.join(L))))
    before=simulate(L[:start],initial(nq));assert not(before[f8]&before[f16])
    expected=simulate(L[start:end],before[:])
    new=[f'CSWAP q{f8} q{i+8} q{i+16}' for i in range(6)]
    new += [f'CSWAP q{f8} q{i} q{i+8}' for i in [6,7]]
    new += [f'CX q{f16} q{f8}']
    new += [f'CSWAP q{f8} q{i} q{i+16}' for i in range(6)]
    new += [f'CX q{f16} q{f8}',L[mid],L[mid+7]]
    assert simulate(new,before[:])==expected,'ternary router changed basis'
    return L[:start]+new+L[end:],dict(start=start,end=end,controls=[f8,f16],old_swaps=20,new_swaps=14,legal_inputs_certified=N)

def main():
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');p.add_argument('--tail',action='store_true');a=p.parse_args()
    source=Path(a.input).read_text();out,report=transform(source.splitlines())
    if a.tail:out,report['tail']=replace_tail_pair(out)
    Path(a.output).write_text('\n'.join(out)+'\n')
    report['source_sha256']=hashlib.sha256(source.encode()).hexdigest()
    Path(a.output+'.json').write_text(json.dumps(report,indent=2)+'\n')
    import kickmix as km
    c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb')
    print(json.dumps({k:v for k,v in report.items() if k!='stages'},indent=2))
    print(c.num_qubits,c.operation_statistics())

if __name__=='__main__':main()
