#!/usr/bin/env python3
"""Exact random-measurement parking of the derivative split-overlap carry.

The full-domain identity is carry71 = currentHighLSB39 XOR seedHighLSB.
The seed is decoded from the restored coefficient/address frame immediately
before the coefficient erasures. No original operand changes; the new HMR's
phase is repaired only by Z on the exactly reconstructed carry.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_arithmetic'))
import stage_address as S
from park_outer_top import basis,B,FULL
L=S.L
DEFAULT_CERT=ROOT/'round7_arithmetic/overlap71.certificate.json'

def digest(lines):return hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
def restore_block(cert,target=71,high=39,mapping=None):
 block=S.J.gates(cert['decoder'])+[f'CX q39 q71']
 if mapping is not None:
  block=[re.sub(r'\bq(\d+)\b',lambda m:'q'+str(mapping[int(m[1])]),line)for line in block]
 return block

def transform(lines,certificate):
 merge=lines.index('CCX q71 q39 q37')
 park=next(i for i in range(merge,len(lines))if lines[i]=='CX q71 q39')+1
 stop=lines.index('HMR q61 b33')
 assert park<stop and all(71 not in B.qs(line)for line in lines[park:stop])
 assert not any(line.startswith('SWAP ')for line in lines),'Expand SWAP before legacy full-domain collector'
 pre=S.E.states_at(lines,merge);old=pre[:]
 for line in lines[merge:park]:basis(old,line)
 assert old[71]^old[39]==pre[39]
 measured=old[71];new=old[:];new[71]=0
 for i,line in enumerate(lines[park:stop],park):
  assert all(old[q]==new[q]for q in B.qs(line)),('Changed original operand',i,line)
  basis(old,line);basis(new,line)
 block=restore_block(certificate)
 for line in block:basis(new,line)
 assert new==old,'All restored endpoint wires must match exactly'
 assert new[71]==measured,'Independent fresh HMR phase must cancel exactly'
 bit=max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))+1
 out=lines[:park]+[f'HMR q71 b{bit}']+lines[park:stop]+block+[f'Z q71 if b{bit}']+lines[stop:]
 old_count=B.live_count(lines);new_count=B.live_count(out)
 proof=dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=S.E.N,identity=certificate['identity'],
  park_at=park,restore_at=stop,fresh_random_bit=bit,added_unconditional_toffolis=certificate['decoder_toffolis'],
  fresh_measurement_input_independent=True,fresh_measurement_phase_coefficient_zero=True,
  all_original_operands_unchanged=True,all_endpoint_wires_equal=True,
  old_interval_peak=max(old_count[park:stop]),new_interval_peak=max(new_count[park:stop+1]),
  old_full_peak=max(old_count),new_full_peak=max(new_count),restore_live_before=old_count[stop],
  source_sha256=digest(lines),output_sha256=digest(out),certificate_sha256=hashlib.sha256(json.dumps(certificate,sort_keys=True).encode()).hexdigest())
 return out,proof

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--input',type=Path,default=ROOT/'build/joint.logical.kmx')
 p.add_argument('--output',type=Path,default=ROOT/'round7_arithmetic/overlap71_parked')
 p.add_argument('--certificate',type=Path,default=DEFAULT_CERT)
 a=p.parse_args();data=a.input.read_bytes();source=gzip.decompress(data).decode()if a.input.suffix=='.gz'else data.decode()
 out,proof=transform(source.splitlines(),json.loads(a.certificate.read_text()))
 a.output.with_suffix('.logical.kmx').write_text('\n'.join(out)+'\n')
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
 print(json.dumps(proof,indent=2),flush=True)
if __name__=='__main__':main()
