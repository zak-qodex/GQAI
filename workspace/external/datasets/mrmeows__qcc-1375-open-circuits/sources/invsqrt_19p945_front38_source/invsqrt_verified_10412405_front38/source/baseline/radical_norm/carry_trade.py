#!/usr/bin/env python3
"""Trade a few extra Toffolis for a final carry-wire reduction.

Zero-target resets are certified on the complete legal domain. Standard
MAJ/UMA replacements handle Gidney carries. A remaining simple carry may
be replaced by a four-Toffoli dirty-wire triple control and one sum update.
"""
from pathlib import Path
import argparse, hashlib, json, sys
import borrow_allocator as B
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qubit'))
import cache_products_general as C
import optimize_memory as M

def tail_trade(lines,cap):
    counts=B.live_count(lines)
    for i in range(len(lines)-10):
        if not lines[i].startswith('R q'):continue
        p=M.qs(lines[i])[0]
        if not lines[i+1].startswith('CCX '):continue
        a,b,targ=M.qs(lines[i+1])
        if targ!=p:continue
        j=i+2;wrap=[]
        while j<len(lines) and lines[j].startswith('CX ') and p not in M.qs(lines[j]):
            wrap.append(lines[j]);j+=1
        if not lines[j].startswith(f'CCX q{p} '):continue
        _,t,u=M.qs(lines[j]);j+=1
        if lines[j:j+len(wrap)]!=list(reversed(wrap)):continue
        j+=len(wrap)
        if lines[j]!=f'CX q{p} q{t}' or not lines[j+1].startswith(f'HMR q{p} '):continue
        bit=lines[j+1].split()[2]
        if lines[j+2]!=f'CZ q{a} q{b} if {bit}':continue
        end=j+3
        if max(counts[i:end])<=cap:continue
        if any(set(M.qs(l))&{a,b,t} for l in wrap):continue
        for l in lines[end:]:
            if bit in l.split():
                assert l.startswith('HMR ') and l.split()[2]==bit,'Carry outcome still used'
                break
        dirty=next(q for q in range(22) if q not in {a,b,t,u,p}|{w for l in wrap for w in M.qs(l)})
        gates=wrap+[f'CCX q{a} q{b} q{dirty}',f'CCX q{dirty} q{t} q{u}',
                    f'CCX q{a} q{b} q{dirty}',f'CCX q{dirty} q{t} q{u}']+list(reversed(wrap))+[f'CCX q{a} q{b} q{t}']
        return lines[:i]+gates+lines[end:],dict(start=i,end=end,a=a,b=b,t=t,u=u,carry=p,dirty=dirty,extra_toffolis=3)
    return lines,None

def transform(lines,cap):
    groups,contexts,maxq=C.analyze(lines,3133452)
    zero={p['line'] for g in groups for p in g if p['zero_target']}
    annotated=[]
    for i,l in enumerate(lines):
        if i in zero and (not annotated or annotated[-1]!='R '+l.split()[3]):annotated.append('R '+l.split()[3])
        annotated.append(l)
    M.live_count=B.live_count
    stages,blocked=M.select_stages(annotated,cap)
    out=M.rewrite_stages(annotated,stages)
    out,allocation=B.recolor(out)
    tails=[]
    while max(B.live_count(out))>cap:
        out,change=tail_trade(out,cap)
        if change is None:break
        tails.append(change);out,allocation=B.recolor(out)
    # The emitted clean resets are proved by analyze as well as at insertion.
    C.analyze(out,3133452)
    return out,dict(cap=cap,Q=allocation['Q'],stages=stages,tails=tails,
                    extra_toffolis=len(stages)+3*len(tails),initial_blocked=len(blocked),legal_inputs_certified=3133452)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,required=True);a=ap.parse_args()
    source=Path(a.input).read_text();out,report=transform(source.splitlines(),a.cap)
    p=Path(a.output);p.write_text('\n'.join(out)+'\n');report['source_sha256']=hashlib.sha256(source.encode()).hexdigest()
    p.with_suffix('.trade.json').write_text(json.dumps(report,indent=2)+'\n')
    import kickmix as km
    c=km.Circuit('\n'.join(out)+'\n');c.to_file(str(p.with_suffix('.kmb')),format='kmb')
    print(json.dumps(report,indent=2));print(c.num_qubits,c.operation_statistics())
