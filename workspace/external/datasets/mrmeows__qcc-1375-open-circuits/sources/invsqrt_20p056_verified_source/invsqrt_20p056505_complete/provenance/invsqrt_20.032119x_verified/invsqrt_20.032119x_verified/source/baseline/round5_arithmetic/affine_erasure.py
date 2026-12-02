#!/usr/bin/env python3
"""Erase a closed affine target subspace before its arithmetic suffix.

Classical outcomes carry the dual linear frame: CX(a,b) on already erased
targets becomes m[a] ^= m[b]. External writes become conditioned phases.
No nonlinear or diagonal use of an erased target may be crossed.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d) for d in ('round5_arithmetic','radical_norm','official/kickmix')]
import kickmix as km
import borrow_allocator as B
import early_target_erasure as E


def scan(lines, max_targets=8, horizon=5000, allow_z=False):
    ops=[l.split()[0] for l in lines]
    wires=[B.qs(l) for l in lines]
    ds=E.depths(lines)
    next_hmr=[{} for _ in range(len(lines)+1)]
    nxt={}
    for i in reversed(range(len(lines))):
        if ops[i]=='HMR':nxt=dict(nxt);nxt[wires[i][0]]=i
        next_hmr[i]=nxt
    found=[];reasons={}
    for start,op in enumerate(ops):
        if op!='CCX' or ds[start]:continue
        targets={wires[start][-1]};failure=None
        while True:
            ends={q:next_hmr[start].get(q) for q in targets}
            if any(p is None or ds[p] for p in ends.values()):failure='no_unconditional_hmr';break
            end=max(ends.values())
            if end-start>horizon:failure='horizon';break
            added=None;count=0
            for i in range(start,end+1):
                active={q for q in targets if i<=ends[q]}
                hit=active.intersection(wires[i])
                if not hit:continue
                op=ops[i];q=wires[i]
                if op=='HMR':
                    assert q[0] in active and ends[q[0]]==i
                elif op=='X' or (allow_z and op=='Z'):pass
                elif op=='CX':
                    a,t=q
                    if a in active and t not in active:
                        if t in targets:failure='reused_target';break
                        added=t;break
                elif op=='CCX':
                    if q[0] in active or q[1] in active:failure='nonlinear_control';break
                    assert q[-1]in active
                    count+=1
                elif op=='SWAP':
                    missing=set(q)-active
                    if missing:
                        if missing&targets:failure='reused_target';break
                        added=next(iter(missing));break
                else:failure=op;break
            if failure:break
            if added is not None:
                targets.add(added)
                if len(targets)>max_targets:failure='too_many_targets';break
                continue
            found.append(dict(start=start,end=end,targets=sorted(targets),
                              erasures={str(q):p for q,p in ends.items()},removed_toffolis=count))
            break
        if failure:reasons[failure]=reasons.get(failure,0)+1
    return found,reasons


def transform_one(lines,c):
    lines=list(lines);start,end=c['start'],c['end'];ends={int(q):p for q,p in c['erasures'].items()}
    first_bit=1+max(map(int,E.BRE.findall('\n'.join(lines))),default=-1)
    bits={q:first_bit+j for j,q in enumerate(c['targets'])}
    out=lines[:start]+[f'HMR q{q} b{bits[q]}'for q in c['targets']]
    mapping={};converted=[]
    def rename(line):
        return E.BRE.sub(lambda m:f'b{mapping.get(int(m[1]),int(m[1]))}',line)
    for i in range(start,len(lines)):
        source=lines[i];op=source.split()[0];q=B.qs(source)
        active={target for target,p in ends.items()if i<=p}
        if op=='HMR':
            old=int(E.BRE.search(source)[1])
            if q[0]in active:
                assert ends[q[0]]==i
                mapping[old]=bits[q[0]]
                converted.append(dict(line=i,source=source,replacement=[]));continue
            mapping.pop(old,None)
            out.append(source);continue
        line=rename(source)
        if not active.intersection(q):out.append(line);continue
        condition=line.split(' if ',1)[1]if' if 'in line else None
        emitted=[]
        if op=='Z':
            assert q[0] in active
            emitted=[f'BIT_INVERT b{bits[q[0]]}']
        elif op=='CX'and q[0]in active:
            assert q[1]in active
            emitted=[f'BIT_INVERT b{bits[q[0]]} if b{bits[q[1]]}']
        elif op=='SWAP':
            assert set(q)<=active
            a,b=[bits[t]for t in q]
            emitted=[f'BIT_INVERT b{a} if b{b}',f'BIT_INVERT b{b} if b{a}',f'BIT_INVERT b{a} if b{b}']
        else:
            assert q[-1]in active
            bit=bits[q[-1]]
            if op=='X':emitted=[f'PUSH_CONDITION if b{bit}','NEG','POP_CONDITION']
            elif op=='CX':emitted=[f'Z q{q[0]} if b{bit}']
            elif op=='CCX':
                assert not active.intersection(q[:-1])
                emitted=[f'CZ q{q[0]} q{q[1]} if b{bit}']
            else:raise AssertionError((i,line))
        if condition:emitted=['PUSH_CONDITION if '+condition]+emitted+['POP_CONDITION']
        out.extend(emitted);converted.append(dict(line=i,source=source,replacement=emitted))
    report=dict(c,first_fresh_bit=first_bit,measurement_bits=bits,converted=converted)
    return out,report


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--max-targets',type=int,default=8)
    ap.add_argument('--horizon',type=int,default=5000)
    ap.add_argument('--allow-z',action='store_true',help='Commute Pauli Z by flipping the classical X-measurement outcome.')
    ap.add_argument('--scan-only',action='store_true')
    args=ap.parse_args();args.output.parent.mkdir(exist_ok=True,parents=True)
    source=args.input.read_text();lines=source.splitlines()
    changes=[];scans=[]
    while True:
        found,reasons=scan(lines,args.max_targets,args.horizon,args.allow_z)
        scans.append(dict(candidate_count=len(found),failure_reasons=reasons,
                          candidates=found))
        print('SCAN',len(found),'candidates',reasons,flush=True)
        if not found or args.scan_only:break
        c=max(found,key=lambda c:(c['removed_toffolis'],-len(c['targets']),-c['start']))
        lines,report=transform_one(lines,c);changes.append(report)
        print('ERASE',c,flush=True)
    report=dict(source_sha256=hashlib.sha256(source.encode()).hexdigest(),allow_z=args.allow_z,scans=scans,changes=changes,
                removed_static_toffolis=sum(c['removed_toffolis']for c in changes))
    if changes:
        args.output.with_suffix('.logical.kmx').write_text('\n'.join(lines)+'\n')
        lines,report['allocation']=B.recolor(lines)
        raw=args.output.with_suffix('.raw.kmx');raw.write_text('\n'.join(lines)+'\n')
        env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
        subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),
                        str(args.output.with_suffix('.kmx')),'--simplify-zero','--decompose-swaps'],
                       cwd=ROOT,env=env,check=True)
        binary=args.output.with_suffix('.kmb');c=km.Circuit.from_file(binary);s=c.operation_statistics()
        report.update(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,
                      fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),
                      circuit_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    args.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items()if k not in ('changes','scans','allocation')},indent=2),flush=True)


if __name__=='__main__':main()
