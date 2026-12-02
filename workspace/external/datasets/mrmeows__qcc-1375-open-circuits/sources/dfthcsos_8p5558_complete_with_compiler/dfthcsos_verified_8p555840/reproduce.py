"""Rebuild the exact saved circuits, prove them, and run the unchanged official verifier."""
from pathlib import Path
import argparse,hashlib,json,os,sys,zipfile,time
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='2'
ROOT=Path(__file__).resolve().parent
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def check_pins():
 if not __debug__:raise RuntimeError('Official assertions must remain enabled.')
 for rel,digest in json.loads((ROOT/'runtime_and_input_hashes.json').read_text()).items():
  if sha(ROOT/rel)!=digest:raise RuntimeError('Changed pinned file: '+rel)
 expected=json.loads((ROOT/'verification/integrity.json').read_text())
 with zipfile.ZipFile(ROOT/'dfthcsos/submission.npz') as z:
  for key,digest in expected['protected_raw_NPY_sha256'].items():
   if hashlib.sha256(z.read(key)).hexdigest()!=digest:raise RuntimeError('Changed protected NPY member: '+key)
 return expected
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True)
 p.add_argument('--verify-only',action='store_true')
 p.add_argument('--native-shots',type=int,default=1,help='Additional arbitrary-target checks per component; full official verification always uses64.')
 a=p.parse_args();started=time.monotonic();identity=check_pins()
 if a.out.exists():raise FileExistsError(a.out)
 sys.path[:0]=[str(ROOT/'runtime/kickmix'),str(ROOT/'runtime'),str(ROOT/'compiler')]
 import kickmix
 if sha(kickmix.__file__)!=identity['official_native_binary_sha256']:raise RuntimeError('Incorrect native Kickmix binary.')
 from dfthcsos.verify import verify
 if a.verify_only:
  a.out.mkdir(parents=True);directory=ROOT/'dfthcsos';component=None
 else:
  from certificate_rebuild import rebuild_family
  component=rebuild_family(ROOT,a.out,native_shots=a.native_shots)
  directory=a.out/'dfthcsos'
 before={str(x.name):sha(x) for x in directory.iterdir() if x.is_file()}
 result=verify(directory,shots_per_address=64,salt='dfthcsos-bridge-portable-rebuild')
 after={str(x.name):sha(x) for x in directory.iterdir() if x.is_file()}
 if before!=after:raise RuntimeError('Submission changed during verification.')
 (a.out/'official_verifier.json').write_text(json.dumps(result,indent=2)+'\n')
 check_pins()
 if result['status']!='PASS':raise RuntimeError('Official verification failed.')
 expected=json.loads((ROOT/'verification/official_verifier.json').read_text())
 for k in ['toffoli_count','num_qubits','brot','batch_size','num_circuits']:
  if result[k]!=expected[k]:raise RuntimeError('Unexpected official resource: '+k)
 if abs(result['score']/expected['score']-1)>1e-10:raise RuntimeError('Official cost differs from saved endpoint.')
 report=dict(status='PASS',full_unchanged_official_verifier=True,shots_per_address=64,
  source_pins_checked_before_and_after=True,submission_bytes_unchanged_during_verification=True,
  protected_raw_NPY_sha256=identity['protected_raw_NPY_sha256'],
  circuit_and_NPZ_byte_identical_rebuild=None if component is None else component['all_circuit_bytes_identical'] and component['NPZ_byte_identical'],
  exact_arbitrary_target_all_HMR_proofs=None if component is None else component['all_saved_byte_proofs_passed'],
  official_score=result['score'],reference_cost=3355599588.3155365,
  chemistry_ratio=3355599588.3155365/result['score'],elapsed_seconds=time.monotonic()-started)
 (a.out/'reproduction.json').write_text(json.dumps(report,indent=2)+'\n')
 print(json.dumps(result,indent=2),flush=True);print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':main()

