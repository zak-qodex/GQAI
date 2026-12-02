#!/usr/bin/env python3
"""Inspect exact post-inner coefficient decoders with small truth tables."""
from pathlib import Path
import argparse
import hashlib
import itertools
import json
import os
import re
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path[:0]=[str(ROOT/d)for d in ('radical_phase','radical_linear','radical_newton','qubit')]
from address_probe import states_at,unpack,N
from address_park import outer_runs
import address_quadratic as A
import phase_lword_delay as D


def inspect(lines,checkpoint,targets,addr,first):
    state=states_at(lines,checkpoint);tables={}
    for q,value in enumerate(state):
        if not value:continue
        bits=unpack(value);table=bits[first]
        if np.array_equal(bits,table[addr]):
            tables[q]=int.from_bytes(np.packbits(table,bitorder='little').tobytes(),'little')
    assert set(targets)<=set(tables)
    variables=[];basis={};A.add(basis,(1<<256)-1,1<<127)
    for q,value in tables.items():
        if q in targets:continue
        residual,_=A.add(basis,value,1<<len(variables))
        if residual:variables.append(q)
    pairs=list(itertools.combinations(range(len(variables)),2));qb={};kernels=[]
    for k,(i,j) in enumerate(pairs):
        rem,_=A.reduce(basis,tables[variables[i]]&tables[variables[j]])
        rem,combo=A.add(qb,rem,1<<k)
        if not rem:kernels.append(combo)
    outputs=[]
    for target in targets:
        rem,linear=A.reduce(basis,tables[target]);rem,pm=A.reduce(qb,rem)
        outputs.append(dict(target=target,in_quadratic_span=not rem,
                            particular_rank=None if rem else A.rank(A.matrix(pm,pairs,len(variables)))))
    return dict(checkpoint=checkpoint,eligible_wires=list(tables),variables=variables,
                independent_affine_dimension=len(basis),quadratic_residual_rank=len(qb),
                quadratic_kernel_dimension=len(kernels),outputs=outputs,
                tables={str(q):hex(v)for q,v in tables.items()})


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--build-report',type=Path,default=ROOT/'round4_root/shared51_late20.build.json')
    args=ap.parse_args();source=args.input.read_text();lines=source.splitlines()
    data=json.loads(args.build_report.read_text())['structural']['parity_lword']
    cert=data['certificate'];old=D.decoder_gates(cert)+cert['unmix_gates']
    hits=[i for i in range(len(lines)-len(old)+1)if lines[i:i+len(old)]==old]
    assert len(hits)==1,hits
    start=hits[0];stop=start+len(old);targets=cert['targets']
    outer=outer_runs(lines)[0][0]
    assert not any(set(targets)&set(map(int,re.findall(r'\bq(\d+)\b',l)))for l in lines[stop:outer])
    xs=np.arange(1,N+1,dtype=np.uint32);shifts=21-(np.frexp(xs)[1].astype(np.uint32)-1)
    norm=xs<<shifts;addr=((norm>>14)&127)+128*(shifts&1)
    _,first=np.unique(addr,return_index=True)
    # Before the first post-inner curvature erasure, after all such erasures,
    # and after the final folded derivative cleanup immediately before outer.
    last_flip=max(i for i in range(stop,outer)if lines[i].startswith('CX q6 '))
    checkpoints=sorted(set([last_flip+1,outer]+[i for i in range(last_flip+1,outer)if lines[i].startswith('HMR ')][:2]))
    # The last q6 operation may be the curvature reset; include the end of
    # the contiguous row-sign block as an earlier, richer checkpoint.
    row_end=next(i for i in range(stop,outer)if lines[i].startswith('CX q6 ')and
                 i+1<outer and not lines[i+1].startswith('CX q6 ')and
                 sum(lines[j].startswith('CX q6 ')for j in range(max(stop,i-15),i+1))>=8)
    checkpoints=sorted(set(checkpoints+[row_end+1]))
    report=dict(source_sha256=hashlib.sha256(source.encode()).hexdigest(),decoder_start=start,
                decoder_stop=stop,old_toffolis=data['new_toffolis'],targets=targets,
                outer_start=outer,checkpoints=[])
    for checkpoint in checkpoints:
        result=inspect(lines,checkpoint,targets,addr,first)
        report['checkpoints'].append(result)
        print(json.dumps({k:v for k,v in result.items()if k not in ('tables','eligible_wires','variables')}),flush=True)
        args.output.write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
