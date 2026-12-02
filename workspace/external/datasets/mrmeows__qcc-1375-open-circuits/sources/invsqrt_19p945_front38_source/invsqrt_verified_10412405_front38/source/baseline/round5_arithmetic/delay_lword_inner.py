#!/usr/bin/env python3
"""Reconstruct omitted L coefficients after inner Horner arithmetic.

The four coefficients are idle throughout inner arithmetic. Their exact
post-inner decoder uses retained coefficient/curvature table functions.
Shared parity products act on several outputs without clean scratch.
"""
from pathlib import Path
import argparse
import hashlib
import itertools
import json
import os
import random
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path[:0]=[str(ROOT/d)for d in ('radical_phase','radical_linear','qubit','round4_root')]
import address_quadratic as A
import address_joint as J
import phase_lword_delay as D
from address_probe import states_at,N
from implicit_curvature import parity_product_gates

MASK=(1<<256)-1
TARGETS=[58,28,52,51]


def parity(names,tables):
    answer=0
    for q in names:answer^=MASK if q==-1 else tables[q]
    return answer


def fit(probe,output,seconds=30,trials=16):
    checkpoint=next(c for c in probe['checkpoints']if c['checkpoint']==11917)
    tables={int(q):int(v,16)for q,v in checkpoint['tables'].items()}
    variables=checkpoint['variables'];n=len(variables);pairs=list(itertools.combinations(range(n),2))
    base={};A.add(base,MASK,1<<n)
    for i,q in enumerate(variables):A.add(base,tables[q],1<<i)
    assert len(base)==n+1
    qb={};kernels=[]
    for k,(i,j)in enumerate(pairs):
        rem,_=A.reduce(base,tables[variables[i]]&tables[variables[j]])
        rem,co=A.add(qb,rem,1<<k)
        if not rem:kernels.append(A.matrix(co,pairs,n))
    forms=[]
    for selection in range(1,16):
        value=parity([q for i,q in enumerate(TARGETS)if selection>>i&1],tables)
        rem,_=A.reduce(base,value);rem,pm=A.reduce(qb,rem);assert not rem
        forms.append(A.matrix(pm,pairs,n))
    problem=output.with_suffix('.minrank.txt');solution=output.with_suffix('.minrank.result')
    problem.write_text(f'{n} {len(kernels)} 15\n'+'\n'.join(' '.join(map(str,row))for row in kernels+forms)+'\n')
    subprocess.run([str(ROOT/'round4_root/minrank'),str(problem),str(solution),str(seconds),'50262917'],check=True)
    raw=solution.read_text().splitlines();nn,nt,attempts=map(int,raw[0].split());assert(nn,nt)==(n,15)
    choices=[]
    for selection,line in enumerate(raw[1:],1):
        rank,*rows=map(int,line.split());assert rank==A.rank(rows)
        choices.append((selection,rows,rank))
    print('RANKS',[(s,r)for s,rows,r in choices],flush=True)
    rng=random.Random(50262918);best=None
    for trial in range(trials):
        order=choices[:]
        if trial:rng.shuffle(order)
        else:order.sort(key=lambda z:(z[2],z[0].bit_count(),z[0]))
        output_basis={};selected=[]
        for item in order:
            rem,_=A.add(output_basis,item[0],0)
            if rem:selected.append(item)
            if len(selected)==4:break
        assert len(selected)==4
        products=J.shared_factor([rows for s,rows,r in selected],n,rng,wide=True)
        print('FACTOR',trial,'Toffolis',len(products),'frame',[s for s,rows,r in selected],flush=True)
        if best is not None and len(products)>=best['toffolis']:continue
        def names(mask):return [q for i,q in enumerate(variables)if mask>>i&1]
        encoded=[dict(left=names(u),right=names(v),targets=[TARGETS[j]for j in targets])for u,v,targets in products]
        linear=[]
        for j,(selection,rows,rank)in enumerate(selected):
            value=parity([q for k,q in enumerate(TARGETS)if selection>>k&1],tables)
            for product in encoded:
                if TARGETS[j]in product['targets']:value^=parity(product['left'],tables)&parity(product['right'],tables)
            rem,comb=A.reduce(base,value);assert not rem
            linear.append(dict(target=TARGETS[j],controls=([-1]if comb>>n&1 else[])+names(comb)))
        frame=[s for s,rows,r in selected];rows=frame[:];unmix=[]
        for j in range(4):
            k=next(k for k in range(j,4)if rows[k]>>j&1)
            if k!=j:
                for a,b in ((k,j),(j,k),(k,j)):
                    rows[b]^=rows[a];unmix.append(f'CX q{TARGETS[a]} q{TARGETS[b]}')
            for k in range(4):
                if k!=j and rows[k]>>j&1:
                    rows[k]^=rows[j];unmix.append(f'CX q{TARGETS[j]} q{TARGETS[k]}')
        assert rows==[1,2,4,8]
        best=dict(targets=TARGETS,variables=variables,products=encoded,linear=linear,unmix=unmix,
                  output_frame=frame,toffolis=len(products),rank_search_attempts=attempts,
                  rank_search_seconds=seconds,trial=trial,verified_addresses=256,
                  fit_source_sha256=probe['source_sha256'],fit_checkpoint=11917)
        output.write_text(json.dumps(best,indent=2)+'\n')
    return best


def gates(certificate):
    out=[]
    for p in certificate['products']:
        target,*other=p['targets'];fanout=[f'CX q{target} q{q}'for q in other]
        out+=fanout+parity_product_gates(target,p['left'],p['right'],[])+fanout
    for r in certificate['linear']:
        for q in r['controls']:out.append(f'X q{r["target"]}'if q==-1 else f'CX q{q} q{r["target"]}')
    return out+certificate['unmix']


def transform(lines,certificate,build_report):
    previous=build_report['structural']['parity_lword'];old=D.decoder_gates(previous['certificate'])+previous['certificate']['unmix_gates']
    hits=[i for i in range(len(lines)-len(old)+1)if lines[i:i+len(old)]==old]
    assert len(hits)==1,hits
    start=hits[0];stop=start+len(old)
    needle=['CX q37 q6','CX q44 q37','CX q44 q38','HMR q38 b0','CZ q6 q37 if b0']
    matches=[i for i in range(stop,len(lines)-len(needle)+1)if lines[i:i+len(needle)]==needle]
    assert len(matches)==1,matches
    late=matches[0];targets=set(certificate['targets'])
    import re
    assert not any(targets&set(map(int,re.findall(r'\bq(\d+)\b',line)))for line in lines[stop:late])
    new=gates(certificate)
    result=lines[:start]+lines[stop:late]+new+lines[late:]
    checkpoint=start+(late-stop)+len(new)
    expected=states_at(lines,late);actual=states_at(result,checkpoint)
    assert actual==expected,'Late coefficient decoder changes the full-domain state'
    report=dict(old_start=start,old_stop=stop,new_before=late,new_checkpoint=checkpoint,
                old_toffolis=previous['new_toffolis'],new_toffolis=certificate['toffolis'],
                extra_toffolis=certificate['toffolis']-previous['new_toffolis'],
                exact_restoration_inputs=N,targets=sorted(targets),no_new_measurements=True,
                all_other_wires_restored=True,source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest())
    return result,report


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--probe',type=Path,default=ROOT/'round5_arithmetic/late_lword_probe.json')
    ap.add_argument('--certificate',type=Path)
    ap.add_argument('--seconds',type=float,default=30)
    ap.add_argument('--trials',type=int,default=16)
    ap.add_argument('--build-report',type=Path,default=ROOT/'round4_root/shared51_late20.build.json')
    args=ap.parse_args();args.output.parent.mkdir(exist_ok=True,parents=True)
    cert=json.loads(args.certificate.read_text())if args.certificate else fit(json.loads(args.probe.read_text()),args.output.with_suffix('.certificate.json'),args.seconds,args.trials)
    output,report=transform(args.input.read_text().splitlines(),cert,json.loads(args.build_report.read_text()))
    args.output.write_text('\n'.join(output)+'\n')
    report['output_sha256']=hashlib.sha256(args.output.read_bytes()).hexdigest()
    args.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':main()
