#!/usr/bin/env python3
"""Independent full-domain comparison of pre-high-phase measurement ledgers.

Existing unmatched deferred phases may survive the prefix; they must agree
exactly. New independent outcomes must have zero phase coefficient. This
reviewer expects the pre-recolor physical labels, as in the native splice.
"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_phase'))
from tagged_normalization import P,pack_bits

def analyze(lines,nq):
 xs=np.arange(1,P.N+1,dtype=np.uint32);q=[0]*nq
 for j in range(22):q[j]=pack_bits((xs>>j)&1)
 bits={};writes={};phase={};measurements=[]
 def toggle_phase(symbols,value):
  for sym in symbols:phase[sym]=phase.get(sym,0)^value
 for i,l in enumerate(lines):
  op=l.split()[0];w=P.qs(l);bs=list(map(int,P.BRE.findall(l)))
  if op=='HMR':
   assert ' if 'not in l
   b=bs[0];writes[b]=writes.get(b,0)+1;sym=(b,writes[b])
   bits[b]={sym};toggle_phase({sym},q[w[0]])
   measurements.append(dict(index=i,wire=w[0],bit=b,write_ordinal=writes[b]))
   P.basis_step(q,l)
  elif op=='BIT_INVERT':
   bits.setdefault(bs[0],set());bits[bs[0]]^=bits[bs[1]]if len(bs)>1 else{(-1,0)}
  elif op in('BIT_STORE0','BIT_STORE1'):
   assert ' if 'not in l;bits[bs[0]]=set()if op=='BIT_STORE0'else{(-1,0)}
  elif op in('Z','CZ','CCZ','NEG'):
   value=P.MASK
   for v in w:value&=q[v]
   toggle_phase(bits[bs[0]]if bs else{(-1,0)},value)
  else:
   assert op not in('PUSH_CONDITION','POP_CONDITION','Z_POW')and ' if 'not in l,l
   P.basis_step(q,l)
 return q,{k:v for k,v in phase.items()if v},measurements

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--old',type=Path,required=True);ap.add_argument('--new',type=Path,required=True)
 ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 oldtext=a.old.read_text();newtext=a.new.read_text();old=oldtext.splitlines();new=newtext.splitlines()
 oldstop=next(i for i,l in enumerate(old)if l.startswith('Z_POW '));newstop=next(i for i,l in enumerate(new)if l.startswith('Z_POW '))
 nq=1+max(P.qs(oldtext+'\n'+newtext));oq,op,om=analyze(old[:oldstop],nq);nqv,npv,nm=analyze(new[:newstop],nq)
 assert oq==nqv,[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(oq,nqv))if a!=b]
 assert op==npv,dict(old=list(op),new=list(npv))
 residual=[dict(bit=k[0],write_ordinal=k[1],nonzero_inputs=v.bit_count(),function_sha256=hashlib.sha256(v.to_bytes((P.N+7)//8,'little')).hexdigest())for k,v in sorted(op.items())]
 report=dict(status='INDEPENDENT_FULL_DOMAIN_PREFIX_PHASE_PASS',full_domain_inputs=P.N,
  old_source_sha256=hashlib.sha256(oldtext.encode()).hexdigest(),new_source_sha256=hashlib.sha256(newtext.encode()).hexdigest(),
  old_prefix_stop=oldstop,new_prefix_stop=newstop,all_wire_functions_equal=True,
  surviving_old_measurement_phase_coefficients_equal=True,new_outcome_coefficients_all_zero=True,
  old_prefix_measurements=len(om),new_prefix_measurements=len(nm),unchanged_deferred_phase_functions=residual,
  audit_scope='Pre-recolor physical source through first high-phase rotation; no circuit modifications.')
 a.output.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
