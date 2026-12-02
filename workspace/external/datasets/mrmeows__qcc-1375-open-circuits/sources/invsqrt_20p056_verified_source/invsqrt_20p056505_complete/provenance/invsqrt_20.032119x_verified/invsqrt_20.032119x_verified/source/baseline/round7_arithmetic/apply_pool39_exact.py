#!/usr/bin/env python3
"""Replay the frozen pool39 table with native-SWAP-aware endpoint proof."""
from pathlib import Path
import argparse,gzip,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/'round7_arithmetic'),str(ROOT/'round7_memory')]
from address_inplace_physical import full_at,B,km
import apply_refined_l7_lookup as A
import address_probe
# The frozen verifier helper imports this collector at call time. Its old
# implementation ignores native SWAP; the selected compiled circuit has SWAP.
# This changes only the independent proof engine, never emitted operations.
address_probe.states_at=full_at

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
 p.add_argument('--certificate',type=Path,default=ROOT/'round7_memory/l7_initial_pool39.certificate.json.gz')
 a=p.parse_args();source=a.input.read_text();cert=json.loads(gzip.decompress(a.certificate.read_bytes()))
 out,proof=A.transform(source.splitlines(),cert);text='\n'.join(out)+'\n'
 c=km.Circuit(text);s=c.operation_statistics();a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
 proof.update(endpoint_collector='Exact full-domain bitset simulation including native SWAP',source_sha256=hashlib.sha256(source.encode()).hexdigest(),
  certificate_sha256=hashlib.sha256(a.certificate.read_bytes()).hexdigest(),text_sha256=hashlib.sha256(text.encode()).hexdigest(),
  kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),Q=c.num_qubits,static_toffolis=s.num_toffoli_like,
  T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),peak_live=max(B.live_count(out)))
 a.output.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
 print('RESULT',json.dumps({k:v for k,v in proof.items()if k not in ['bootstrap','decoders','pool','wire_mapping']}),flush=True)
if __name__=='__main__':main()
