"""Price the complete official shape before assuming a bit-width cliff.

These are exact resource-model calculations, not accuracy or circuit PASS results.
The reported Q is exact for any128-qubit-cap-compliant ANGLE family at the given J.
"""
from pathlib import Path
import argparse,hashlib,importlib.util,json,math
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path)
 p.add_argument('--model',type=Path)
 a=p.parse_args();root=Path(__file__).resolve().parent
 model=a.model or root/'runtime/dfthcsos/scoreinfra/costs_prepare.py'
 spec=importlib.util.spec_from_file_location('unchanged_prepare_model',model)
 import sys
 mod=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mod;spec.loader.exec_module(mod)
 rows=[]
 for B in [129,128,127]:
  for J in [3,4]:
   for bits in [8,7]:
    m=mod.SpinFreeData_V1(R=10,B=B,C=60,N=76,chi=10,beta=bits)
    o=m.outer_state_prep_qubit_cost();i=m.inner_state_prep_qubit_cost()
    selection=(76+10*B-1).bit_length();angle_scratch_max=128-selection-J*bits
    persistent=o['persistent']+i['persistent']+J*bits;temp=max(o['temporary'],i['temporary'])
    q=persistent+max(temp,angle_scratch_max);assert angle_scratch_max<=temp
    word=math.ceil(math.log2(B))+11;block=2**m.find_qroam_size_to_minimize_global_temp_ancilla(word)
    fixed=m.outer_state_prep()+m.inner_state_prep()+m.givens_rotations()
    rows.append(dict(R=10,B=B,C=60,brot=bits,J=J,Q=q,inner_QROAM_block=block,
      state_prep_persistent=o['persistent']+i['persistent'],angle_persistent=J*bits,
      outer_temporary=o['temporary'],inner_temporary=i['temporary'],fixed_T=fixed,
      target13p5_maximum_total_T=3355599588.3155365/(13.5*47.49930723991187*q),
      accuracy_verified_in_this_preflight=False,circuits_built_by_this_preflight=False))
 inverse,dqi=19.52,49.29
 result=dict(status='EXACT_RESOURCE_PREFLIGHT_NO_NEW_CHEMISTRY_PASS',model_sha256=hashlib.sha256(model.read_bytes()).hexdigest(),
  rows=rows,latest_user_other_task_factors=dict(invsqrt=inverse,dqi=dqi),
  required_chemistry_for_overall={str(s):s**3/(inverse*dqi) for s in [23.35,35,37]},
  mixed_precision_contract='All word registers must have the same brot. Sparse eight-bit corrections remain priced at brot8 under the unchanged interface.',
  normalization='For fixed Lambda and gap<Lambda, d(lambda_eff)/d(gap)=(Lambda-gap)/lambda_eff>0.',
  fixed_shift_lambda_lower_bound=46.78617959252637)
 text=json.dumps(result,indent=2)+'\n'
 if a.out:a.out.write_text(text)
 print(text)
if __name__=='__main__':main()

