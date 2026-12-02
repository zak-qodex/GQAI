"""Optional CUDA research reproduction. Attach the competition and Michael Rustad R10 dataset."""
import os,sys,subprocess,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
INPUT=Path(os.environ.get('QCC_INPUT','/kaggle/input'))
COMP=next(p.parents[2] for p in INPUT.rglob('verify_submission_invsqrt.py'))
os.environ['QCC_VERIFIERS']=str(COMP/'verifiers')
os.environ['PYTHONPATH']=os.pathsep.join([str(COMP/'kickmix'),str(COMP/'verifiers'),os.environ.get('PYTHONPATH','')])
source=next(INPUT.rglob('dfthc_r10_b129_c60_brot8.npz'))
assert hashlib.sha256(source.read_bytes()).hexdigest()=='27dda66f38c60821665cfc74e51d1bd2bfd2a7f0d902dbaffcdc5b26543dadad'
(ROOT/'runs').mkdir(exist_ok=True)
def run(script,*args):
    subprocess.run([sys.executable,'-u',str(ROOT/script),*map(str,args)],cwd=ROOT,check=True)
def r(name):return ROOT/'runs'/name
run('ensemble_coalescence.py','--cycles',1,'--input',source)
run('protected_refit.py',r('coalesced_C59.npz'),r('refit_C59.npz'),'--steps',1600)
run('upstream/gauge.py',r('refit_C59.npz'),r('gauge12_C59.npz'),'--sweeps',12)
run('upstream/gauge.py',r('gauge12_C59.npz'),r('gauge42_C59.npz'),'--sweeps',30)
options=['--steps',6000,'--lr',0.000002,'--leak',0,'--cap',0.019995,'--mode','constrained']
run('rank_refit.py',r('gauge42_C59.npz'),r('constrained_C59.npz'),*options)
run('upstream/gauge.py',r('constrained_C59.npz'),r('polished_C59.npz'),'--sweeps',12)
run('rank_refit.py',r('polished_C59.npz'),r('research_C59.npz'),*options)
print('Research trajectory finished. Inspect its native accuracy report; Run All uses the supplied selected payload.')
