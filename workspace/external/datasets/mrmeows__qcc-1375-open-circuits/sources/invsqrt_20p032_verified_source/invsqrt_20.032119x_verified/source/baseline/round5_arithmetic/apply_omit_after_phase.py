#!/usr/bin/env python3
"""Apply a frozen coefficient decoder to a differently scheduled phase one.

The final high-word erasure remains HMR ... b8 even when its shift buffers
are streamed. Initial output writes are removed only when target-only, and
the actual emitted restoration is checked on the complete legal domain.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ('radical_phase','qubit')]
from address_probe import states_at,N
from implicit_curvature import parity_product_gates
QRE=re.compile(r'\bq(\d+)\b')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--certificate',type=Path,required=True)
    args=ap.parse_args();source=args.input.read_text();lines=source.splitlines()
    certificate=json.loads(args.certificate.read_text());targets=certificate['targets']
    start=next(i for i,l in enumerate(lines)if l.startswith('Z_POW '))
    end=next(i+1 for i in range(start,len(lines))if lines[i].startswith('HMR ')and lines[i].split()[2]=='b8')
    assert not any(set(targets)&set(map(int,QRE.findall(l)))for l in lines[start:end])
    state=states_at(lines,end);mask=(1<<N)-1
    def parity(terms):
        value=0
        for q in terms:value^=mask if q==-1 else state[q]
        return value
    restore=[]
    for relation in certificate['relations']:
        actual=parity(relation['linear'])
        for a,b in relation['products']:
            actual^=parity(a)&parity(b)
            restore+=parity_product_gates(relation['target'],a,b,[])
        assert actual==state[relation['target']]
        for q in relation['linear']:
            restore.append(f'X q{relation["target"]}'if q==-1 else f'CX q{q} q{relation["target"]}')
    removed=set()
    for target in targets:
        last=max((i for i in range(start)if lines[i].startswith(f'HMR q{target} ')),default=-1)
        for i in range(last+1,start):
            q=list(map(int,QRE.findall(lines[i])))
            if target not in q:continue
            assert lines[i].startswith(('X ','CX ','R '))and q[-1]==target,(i,lines[i])
            removed.add(i)
    prefix=[line for i,line in enumerate(lines[:end])if i not in removed]
    out=prefix+restore+lines[end:];checkpoint=len(prefix)+len(restore)
    assert states_at(out,checkpoint)==state
    args.output.write_text('\n'.join(out)+'\n')
    report=dict(status='EXACT_CHECKPOINT_PASS',source_sha256=hashlib.sha256(source.encode()).hexdigest(),
                output_sha256=hashlib.sha256(args.output.read_bytes()).hexdigest(),
                certificate_sha256=hashlib.sha256(args.certificate.read_bytes()).hexdigest(),
                first_rotation=start,restore_after=end,new_checkpoint=checkpoint,targets=targets,
                removed_initial_writes=len(removed),extra_toffolis=sum(len(r['products'])for r in certificate['relations']),
                full_domain_inputs=N,all_wires_equal=True,no_new_measurements=True,
                no_phase_or_coefficient_value_change=True)
    args.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
