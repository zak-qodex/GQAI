#!/usr/bin/env python3
"""Certified product caching with HMR-delimited, borrowable input lifetimes."""
from pathlib import Path
import argparse, hashlib, json, sys
import borrow_allocator as B
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'qubit'))
import cache_products_general as C

def alloc(lines):
    out, report = B.recolor(lines)
    return out, report['Q']

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,required=True)
    a=ap.parse_args();source=Path(a.input).read_text();lines=source.splitlines()
    C.O.live_count=B.live_count;C.O.recolor=alloc
    groups,contexts,maxq=C.analyze(lines,3133452)
    selected=C.choose(lines,groups,contexts,a.cap)
    out,Q=C.transform(lines,selected,maxq)
    p=Path(a.output);p.write_text('\n'.join(out)+'\n')
    report=dict(source_sha256=hashlib.sha256(source.encode()).hexdigest(),verified_legal_inputs=3133452,Q=Q,
                expected_mean_toffoli_savings=sum(c['weight'] for c in selected),cache_count=len(selected),selected=selected)
    p.with_suffix('.cache.json').write_text(json.dumps(report,indent=2)+'\n')
    import kickmix as km
    c=km.Circuit('\n'.join(out)+'\n');c.to_file(str(p.with_suffix('.kmb')),format='kmb')
    print({k:v for k,v in report.items() if k!='selected'},flush=True)
    print(c.operation_statistics(),flush=True)

if __name__=='__main__':main()
