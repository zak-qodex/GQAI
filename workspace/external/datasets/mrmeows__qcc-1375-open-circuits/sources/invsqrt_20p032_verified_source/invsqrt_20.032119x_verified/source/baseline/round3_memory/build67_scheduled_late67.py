#!/usr/bin/env python3
"""Reproduce the 67Q candidate with scheduled coarse curvature and shared Shannon57.

Usage: python round3_memory/build67_scheduled_late67.py INPUT.kmb OUTPUT.kmb
This builder uses frozen exact lookup certificates; no coefficient fit runs.
Root's full generator supplies the reflected76 input from the original78Q file.
"""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
for directory in ['radical_norm','radical_newton','radical_phase','radical_linear','round3_memory','qubit','official/kickmix']:
 sys.path.insert(0,str(ROOT/directory))
import kickmix as km
import build_helper
import phase_carry_park
import memory67_relaxed
import coarse_scheduled_late67
build_helper.curvature_generic.transform=coarse_scheduled_late67.transform

EXPECTED_SOURCE='5f318ffb470e37f2b6225444dbccc4572858cde400bc004bb0e4d1223ac09e20'
EXPECTED_RAW_TEXT='9637d84ee119f110114faefd029a396065d9410ed16354f6c07b6ff2c5240ec6'
EXPECTED_FINAL='c73c2f2c3a01a3d265e2e85d486ec5080197ddf41a4e2a015074bd21d6357870'

def digest(data):return hashlib.sha256(data).hexdigest()
def read(relative):return json.loads((ROOT/relative).read_text())

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('input');ap.add_argument('output');args=ap.parse_args()
 source_path=Path(args.input).resolve();output=Path(args.output).resolve();os.chdir(ROOT)
 output.parent.mkdir(parents=True,exist_ok=True);work=output.parent/(output.stem+'_build67');work.mkdir(exist_ok=True)
 source=str(km.Circuit.from_file(source_path))
 assert digest(source.encode())==EXPECTED_SOURCE,'Unexpected normalized source circuit'
 allocated,logical,structural,late=build_helper.build(source,
  read('radical_newton/address_helper_scratch.json'),
  read('round3_memory/l4_extra.json'),
  read('round3_memory/l4_early.phase_lword.json'),
  read('round3_memory/l4.late.json'),
  read('round3_memory/l4_direct.json'),work/'l4_before_late.kmx')
 (work/'l4.logical.kmx').write_text('\n'.join(logical)+'\n')
 logical,parking=phase_carry_park.transform(logical)
 (work/'l4_phasepark.logical.kmx').write_text('\n'.join(logical)+'\n')
 lines,memory=memory67_relaxed.transform('\n'.join(logical)+'\n')
 raw='\n'.join(lines)+'\n'
 assert digest(raw.encode())==EXPECTED_RAW_TEXT,'Raw circuit does not match the frozen scheduled57 candidate'
 raw_path=work/'raw67.kmx';raw_path.write_text(raw)
 # The chosen final product-cache plan is empty; no optimizer tie-break is
 # required here. The following exact pass also certifies final Boolean
 # restoration and every conditional block over the entire legal domain.
 env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
 final_text=output.with_suffix('.kmx')
 subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw_path),str(final_text),
                 '--simplify-zero','--decompose-swaps'],env=env,cwd=ROOT,check=True)
 actual=output.with_suffix('.kmb');final_hash=digest(actual.read_bytes())
 assert final_hash==EXPECTED_FINAL,'Final binary does not match the frozen scheduled57 candidate'
 if actual!=output:actual.replace(output)
 c=km.Circuit.from_file(output);s=c.operation_statistics()
 summary=dict(status='BYTE_IDENTICAL',source_file_sha256=digest(source_path.read_bytes()),
  source_canonical_sha256=digest(source.encode()),raw_text_sha256=digest(raw.encode()),
  circuit_sha256=final_hash,Q=c.num_qubits,static_toffolis=s.num_toffoli_like,
  T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),
  exact_identity_domain=3133452,selected_final_cache_intervals=0)
 output.with_suffix('.build67.json').write_text(json.dumps(dict(summary=summary,structural=structural,parking=parking,memory=memory),indent=2)+'\n')
 print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':main()
