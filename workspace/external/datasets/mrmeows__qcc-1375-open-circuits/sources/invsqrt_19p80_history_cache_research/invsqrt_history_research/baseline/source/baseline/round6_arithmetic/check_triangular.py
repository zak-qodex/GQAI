#!/usr/bin/env python3
"""SDK shot test for the architecture component, not the official verifier."""
from pathlib import Path
from fractions import Fraction
import hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'official/kickmix'))
import kickmix as km

def check(path,batches=16,batch=256):
 c=km.Circuit.from_file(path);rng=np.random.default_rng(621026)
 regs=c.register_data;inp=[q for v in regs.values()for q in v]
 scratch=km.array([km.q(i)for i in range(c.num_qubits)if km.q(i)not in inp])
 sim=km.Simulator(batch_size=batch,counting_operations=True,seed=9102606)
 shifts={name:np.arange(len(reg),dtype=np.uint64)[:,None]for name,reg in regs.items()}
 tobits=lambda v,s:((v[None,:]>>s)&np.uint64(1)).astype(bool)
 for k in range(batches):
  values={name:rng.integers(0,1<<len(reg),batch,dtype=np.uint64)for name,reg in regs.items()}
  sim.clear_for_shot()
  for name,reg in regs.items():sim.write_across_shots(reg,tobits(values[name],shifts[name]))
  sim.do(c)
  for name,reg in regs.items():assert np.array_equal(sim.read_across_shots(reg),tobits(values[name],shifts[name])),name
  assert not sim.read_across_shots(scratch).any(),'Dirty workspace'
  r=values['derivative'].astype(np.int64);d=values['delta'].astype(np.int64)
  q=np.zeros(batch,dtype=np.int64)
  for i in range(14):
   s=13-i;a=(r>>s)+((r>>(s-1))&1)if s else r
   q+=(2*((d>>i)&1)-1)*a
  expected=(values['accumulator'].astype(np.int64)-q)&((1<<21)-1)
  for j,v in enumerate(expected):
   actual=Fraction(sim.read_shot_phase(j))
   assert (actual-Fraction(int(v),1<<35))%2==0,(k,j,actual,int(v))
 stats=sim.operation_statistics()
 return dict(status='PASS',sdk_shots=batch*batches,all_inputs_restored=True,all_workspace_zero=True,
  exact_integer_phase=True,mean_toffolis=stats.num_toffoli_like/(batch*batches),
  circuit_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),official_verifier=False)

if __name__=='__main__':
 paths=[Path(x)for x in sys.argv[1:]]
 for path in paths:
  report=check(path);path.with_suffix('.sdk_check.json').write_text(json.dumps(report,indent=2)+'\n')
  print(path.name,json.dumps(report),flush=True)
