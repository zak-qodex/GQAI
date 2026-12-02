#!/usr/bin/env python3
"""Replay a frozen, exact 256-address coefficient-lookup replacement."""
from pathlib import Path
import argparse,gzip,hashlib,json,sys,os,subprocess
ROOT=Path(__file__).resolve().parent
B=ROOT/'baseline'
os.chdir(B)
sys.path[:0]=[str(B/'round6_memory')]
import remap_pool_lookup as R
L=R.L
# The historical address_probe simulator ignores SWAP. This physical circuit
# contains SWAPs, so use the newer exhaustive simulator, which implements it.
sys.path.insert(0,str(B/'round7_arithmetic'))
import address_inplace_physical as I
import address_probe
address_probe.states_at=I.full_at

def build(src,certificate,out):
    raw=src.read_text();lines=raw.splitlines()
    start=lines.index('HMR q44 b486')+1
    am=lines.index('HMR q20 b326');stop=am-5
    assert [x.split()[0]for x in lines[stop:am]]==['X','CX','CCX','CX','CCX']
    cert=json.loads(gzip.decompress(certificate.read_bytes()))
    lookup=cert['lookup'];table={int(q):int(v,16)for q,v in cert['lookup_table'].items()}
    canonical,_=L.compile_lookup(table,lookup['bootstrap'],lookup['pool'],0,Path('/tmp/unused_round8'),0,1,lookup['decoders'])
    result,proof=R.transform(lines,start,stop,dict(lookup,original_block=canonical))
    end=stop+len(result)-len(lines)
    assert result[:start]==lines[:start] and result[end:]==lines[stop:]
    assert [x for x in result if x.startswith('Z_POW ')]==[x for x in lines if x.startswith('Z_POW ')]
    text='\n'.join(result)+'\n';c=L.km.Circuit(text);stats=c.operation_statistics()
    assert c.num_qubits==63
    assert stats.num_toffoli_like==1481+lookup['toffolis']-188
    out.with_suffix('.kmx').write_text(text);c.to_file(out.with_suffix('.kmb'),format='kmb')
    proof.update(status='EXACT_FULL_DOMAIN_BLOCK_PASS',start=start,stop=stop,replacement_stop=end,Q=c.num_qubits,
      static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
      old_lookup_toffolis=188,new_lookup_toffolis=lookup['toffolis'],unchanged_prefix_and_suffix=True,unchanged_rotations=True,
      source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(certificate.read_bytes()).hexdigest(),
      text_sha256=hashlib.sha256(text.encode()).hexdigest(),circuit_sha256=hashlib.sha256(out.with_suffix('.kmb').read_bytes()).hexdigest())
    out.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print('RESULT',json.dumps({k:v for k,v in proof.items()if k not in ('bootstrap','decoders','pool','wire_mapping')}),flush=True)
    return proof
