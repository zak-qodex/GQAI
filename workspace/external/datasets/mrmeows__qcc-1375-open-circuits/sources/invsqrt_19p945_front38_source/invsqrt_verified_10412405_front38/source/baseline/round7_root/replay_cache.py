#!/usr/bin/env python3
"""Replay a frozen exact cache choice, retaining the exhaustive proof checks."""
from pathlib import Path
import argparse,copy,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round7_phase'))
import cache64 as K

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--certificate',type=Path,required=True)
    a=p.parse_args();certificate=json.loads(a.certificate.read_text())
    source=a.input.read_text();assert hashlib.sha256(source.encode()).hexdigest()==certificate['source_sha256']
    def choose(lines,groups,contexts,cap):
        selected=copy.deepcopy(certificate['selected'])
        identity={rec['line']:number for number,g in enumerate(groups)for rec in g}
        counts=K.B.live_count(lines)
        for rec in selected:
            rec.pop('temp',None)
            assert identity[rec['s']]==identity[rec['e']]
            assert contexts[rec['s']]==contexts[rec['e']]
            assert max(counts[rec['s']:rec['e']+1])<cap
        return selected
    K.C.choose=choose
    sys.argv=[str(ROOT/'round7_phase/cache64.py'),'--input',str(a.input.resolve()),'--output',str(a.output.resolve()),'--cap','64']
    K.main()

if __name__=='__main__':main()
