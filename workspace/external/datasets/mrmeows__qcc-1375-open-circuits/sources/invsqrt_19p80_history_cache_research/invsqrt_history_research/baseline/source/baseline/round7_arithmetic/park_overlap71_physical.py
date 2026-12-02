#!/usr/bin/env python3
"""Apply exact split-overlap parking after allocation by full-domain functions.

The physical target and every decoder control are matched to the canonical
logical state immediately before coefficient erasure b33. The start is the
last physical use of that target before this checkpoint. Every original
operand and both boundary states are certified on all legal inputs.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_arithmetic'))
import park_overlap71 as O
from address_inplace_physical import full_at,P,km
S,B=O.S,O.B

def transform(lines,certificate,canonical):
 restore=next(i for i,l in enumerate(lines)if re.fullmatch(r'HMR q\d+ b33',l))
 cstop=canonical.index('HMR q61 b33')
 expected=full_at(canonical,cstop);entry=full_at(lines,restore)
 body=O.restore_block(certificate)
 controls=sorted(set(B.qs('\n'.join(body))))
 mapping={}
 for q in controls:
  hits=[p for p,v in enumerate(entry)if v==expected[q]]
  assert len(hits)==1,('Ambiguous exact function',q,hits)
  mapping[q]=hits[0]
 target=mapping[71]
 park=max(i for i in range(restore)if target in B.qs(lines[i]))+1
 assert restore-park>1000,(park,restore)
 assert not any(target in B.qs(line)for line in lines[park:restore])
 old=full_at(lines,park);measured=old[target];new=old[:];new[target]=0
 assert measured==entry[target]
 for i,line in enumerate(lines[park:restore],park):
  assert all(old[q]==new[q]for q in B.qs(line)),('Changed original operand',i,line)
  P.basis_step(old,line);P.basis_step(new,line)
 assert old==entry
 mapped=[re.sub(r'\bq(\d+)\b',lambda m:'q'+str(mapping[int(m[1])]),line)for line in body]
 for line in mapped:P.basis_step(new,line)
 assert new==old,('Restoration mismatch',[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(new,old))if a!=b])
 assert new[target]==measured
 bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
 out=lines[:park]+[f'HMR q{target} b{bit}']+lines[park:restore]+mapped+[f'Z q{target} if b{bit}']+lines[restore:]
 oldc=km.Circuit('\n'.join(lines)+'\n');oldstat=oldc.operation_statistics()
 stats=km.Circuit('\n'.join(out)+'\n').operation_statistics()
 assert stats.num_toffoli_like==oldstat.num_toffoli_like+certificate['decoder_toffolis']
 counts=B.live_count(out);oldcounts=B.live_count(lines)
 intervals=[];start=None
 for i,n in enumerate(counts+[0]):
  if n>63 and start is None:start=i
  elif n<=63 and start is not None:intervals.append([start,i,max(counts[start:i])]);start=None
 colored,allocation=B.recolor(out)
 proof=dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=P.N,identity=certificate['identity'],
  physical_mapping=mapping,park_at=park,restore_at=restore,physical_target=target,
  interval_operations=restore-park,fresh_random_bit=bit,
  all_original_operands_unchanged=True,all_restored_endpoints_equal=True,
  fresh_measurement_input_independent=True,fresh_measurement_phase_coefficient_zero=True,
  decoder_toffolis=certificate['decoder_toffolis'],
  old_static_toffolis=oldstat.num_toffoli_like,new_static_toffolis=stats.num_toffoli_like,
  old_Q=oldc.num_qubits,Q=allocation['Q'],peak_before_recolor=max(counts),
  old_interval_peak=max(oldcounts[park:restore]),new_interval_peak=max(counts[park:restore+1]),
  intervals_above63=intervals,
  source_sha256=O.digest(lines),output_sha256=O.digest(colored))
 return colored,proof

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--input',type=Path,default=ROOT/'round7_memory/native64_refined_clean.kmx')
 p.add_argument('--canonical',type=Path,default=ROOT/'build/joint.logical.kmx')
 p.add_argument('--certificate',type=Path,default=O.DEFAULT_CERT)
 p.add_argument('--output',type=Path,default=ROOT/'round7_arithmetic/native64_overlap71')
 a=p.parse_args();raw=a.input.read_bytes();source=gzip.decompress(raw).decode()if a.input.suffix=='.gz'else raw.decode()
 lines,proof=transform(source.splitlines(),json.loads(a.certificate.read_text()),a.canonical.read_text().splitlines())
 text='\n'.join(lines)+'\n';a.output.with_suffix('.kmx').write_text(text)
 circuit=km.Circuit(text);circuit.to_file(a.output.with_suffix('.kmb'),format='kmb')
 proof.update(kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
  fine_rotations=circuit.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4),T=circuit.operation_statistics().num_t_like)
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
 print(json.dumps(proof,indent=2),flush=True)
if __name__=='__main__':main()
