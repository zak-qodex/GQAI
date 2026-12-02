#!/usr/bin/env python3
"""Omit stable coefficient outputs from QROM, restoring them after phase one.

This is exact coefficient storage compression. No derivative precision bit is
dropped during arithmetic and no measurement is introduced by this rewrite.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path[:0]=[str(ROOT/d)for d in ('radical_linear','radical_phase','radical_newton','qubit','official/kickmix')]
import phase_lword_park as P
import highword_parity_products as H
from address_probe import states_at,N
from implicit_curvature import parity_product_gates


def fit(lines,targets):
    start,end=P.boundaries(lines)
    before,after,tables=P.checkpoint_tables(lines,start,end,targets)
    old=H.ALL;H.ALL=tables;stages=[]
    try:
        for j,target in enumerate(targets):
            for products,tries in ((5,200),(6,500),(7,100)):
                found=H.search([target],omit=targets[j+1:],products=products,
                               tries=tries,seed=502617+target+products)
                if 'relations'in found:break
            else:raise ValueError(('No bounded coefficient decoder',target))
            stages.append(found);print('COEFFICIENT',target,'products',len(found['relations'][0]['products']),flush=True)
    finally:H.ALL=old
    return dict(source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
                targets=targets,relations=[r['relations'][0]for r in stages],stages=stages,
                start=start,end=end,verified_addresses=256)


def transform(lines,certificate):
    source='\n'.join(lines)+'\n'
    assert hashlib.sha256(source.encode()).hexdigest()==certificate['source_sha256']
    targets=certificate['targets'];start,end=P.boundaries(lines)
    assert (start,end)==(certificate['start'],certificate['end'])
    before,after,tables=P.checkpoint_tables(lines,start,end,targets)
    assert not any(set(targets)&set(P.qs(line))for line in lines[start:end])
    full=(1<<N)-1
    def parity(terms,state):
        value=0
        for q in terms:value^=full if q==-1 else state[q]
        return value
    restore=[]
    for relation in certificate['relations']:
        for state in (before,after):
            value=parity(relation['linear'],state)
            for left,right in relation['products']:value^=parity(left,state)&parity(right,state)
            assert value==state[relation['target']]
        for left,right in relation['products']:
            restore+=parity_product_gates(relation['target'],left,right,[])
        for q in relation['linear']:
            restore.append(f'X q{relation["target"]}'if q==-1 else f'CX q{q} q{relation["target"]}')
    removed=set()
    for target in targets:
        last=max((i for i in range(start)if lines[i].startswith(f'HMR q{target} ')),default=-1)
        for i in range(last+1,start):
            q=P.qs(lines[i])
            if target not in q:continue
            assert lines[i].startswith(('X ','CX ','R '))and q[-1]==target,(target,i,lines[i])
            removed.add(i)
    prefix=[line for i,line in enumerate(lines[:start])if i not in removed]
    result=prefix+lines[start:end]+restore+lines[end:]
    checkpoint=len(prefix)+(end-start)+len(restore)
    actual=states_at(result,checkpoint)
    assert actual==after,'Coefficient restoration changes another wire'
    report=dict(targets=targets,start=start,end=end,new_checkpoint=checkpoint,
                removed_lookup_writes=len(removed),extra_toffolis=sum(len(r['products'])for r in certificate['relations']),
                exact_restoration_inputs=N,no_measurements_added=True,
                source_sha256=certificate['source_sha256'])
    return result,report


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--targets',type=int,nargs='+',default=[71,72])
    ap.add_argument('--certificate',type=Path)
    args=ap.parse_args();args.output.parent.mkdir(exist_ok=True,parents=True)
    lines=args.input.read_text().splitlines()
    certificate=json.loads(args.certificate.read_text())if args.certificate else fit(lines,args.targets)
    result,report=transform(lines,certificate)
    args.output.write_text('\n'.join(result)+'\n')
    args.output.with_suffix('.certificate.json').write_text(json.dumps(certificate,indent=2)+'\n')
    report['output_sha256']=hashlib.sha256(args.output.read_bytes()).hexdigest()
    args.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':main()
