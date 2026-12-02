#!/usr/bin/env python3
"""Close remaining carry lifetimes using exhaustive-domain MAJ/UMA trades."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'qubit'),str(ROOT/'official/kickmix')]
import carry_trade as T
import kickmix as km


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path);p.add_argument('--cap',type=int,required=True)
    a=p.parse_args();source=a.input.read_text();T.C.hash=lambda value:value
    out,report=T.transform(source.splitlines(),a.cap);text='\n'.join(out)+'\n'
    a.output.with_suffix('.kmx').write_text(text);c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    report.update(source_sha256=hashlib.sha256(source.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),static_toffolis=c.operation_statistics().num_toffoli_like)
    a.output.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':main()
