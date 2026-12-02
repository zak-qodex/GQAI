from pathlib import Path
import ctypes as C,sys,gzip,json,time,argparse
import refine_lookup_fixed as F
E=Path(__file__).resolve().parent
z=C.CDLL('/lib/x86_64-linux-gnu/libz3.so.4')
for name,args,ret in [('Z3_mk_config',[],C.c_void_p),('Z3_mk_context',[C.c_void_p],C.c_void_p),('Z3_eval_smtlib2_string',[C.c_void_p,C.c_char_p],C.c_char_p),('Z3_del_context',[C.c_void_p],None),('Z3_del_config',[C.c_void_p],None)]:
 fn=getattr(z,name);fn.argtypes=args;fn.restype=ret
cfg=z.Z3_mk_config();ctx=z.Z3_mk_context(cfg)
def run(s):return z.Z3_eval_smtlib2_string(ctx,s.encode()).decode()
def xor(terms):
 if not terms:return 'false'
 if len(terms)==1:return terms[0]
 return '(xor '+' '.join(terms)+')'
def var(n):return '(declare-const '+n+' Bool)'
ap=argparse.ArgumentParser();ap.add_argument('--index',type=int,default=24);ap.add_argument('--products',type=int,default=4);ap.add_argument('--seed',type=int,default=23);ap.add_argument('--timeout',type=int,default=120000);ap.add_argument('--space',action='store_true');a=ap.parse_args()
cert=json.loads(gzip.decompress(Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/lookup_certificate.json.gz').read_bytes()))
values,active,remaining,done=F.R.frontier(cert,a.index);old=cert['lookup']['decoders'][a.index]
variables,base,_,_,_=F.D.quadratic_problem(values);n=len(variables);vals=[values[q]for q in variables];r=a.products
names=[f'{s}{k}_{i}' for k in range(r) for s in ['a','b'] for i in range(n)]+[f'c_{i}'for i in range(n+1)]
if a.space:names +=[f'o_{j}'for j in range(len(remaining))]
print('MODEL',n,r,len(names),a.space,flush=True)
run('(set-option :produce-models true)\n'+f'(set-option :timeout {a.timeout})\n(set-option :random-seed {a.seed})\n'+'\n'.join(map(var,names)))
# Row operations among left factors permit this chart whenever its leading
# r-column block is nonsingular. This is a search chart, not an UNSAT proof.
constraints=[]
for k in range(r):
 for i in range(r):constraints.append(f'(assert (= a{k}_{i} '+('true'if i==k else'false')+'))')
if a.space:constraints.append('(assert (or '+' '.join(f'o_{j}'for j in range(len(remaining)))+'))')
goal=int(old['value'],16)
for x in range(256):
 prod=[f'(and {xor([f"a{k}_{i}"for i,v in enumerate(vals)if v>>x&1])} {xor([f"b{k}_{i}"for i,v in enumerate(vals)if v>>x&1])})'for k in range(r)]
 pred=xor(prod+[f'c_{i}'for i,v in enumerate(vals)if v>>x&1]+[f'c_{n}'])
 target=xor([f'o_{j}'for j,v in enumerate(remaining)if v['value']>>x&1])if a.space else('true'if goal>>x&1 else'false')
 constraints.append(f'(assert (= {pred} {target}))')
script='\n'.join(constraints);out=E/f'sat_{a.index}_{a.seed}_{int(a.space)}';out.with_suffix('.smt2').write_text('\n'.join(map(var,names))+'\n'+script+'\n(check-sat)\n')
t=time.monotonic();run(script);status=run('(check-sat)');print('SOLVER',status,'SECONDS',time.monotonic()-t,flush=True)
report=dict(status=status.strip(),seconds=time.monotonic()-t,index=a.index,products=r,chart='first r left-form coefficients are identity',space=a.space)
if status.strip()=='sat':
 model=run('(get-value ('+' '.join(names)+'))');out.with_suffix('.model').write_text(model)
 import re
 mv={k:v=='true'for k,v in re.findall(r'\((\w+)\s+(true|false)\)',model)}
 products=[[[variables[i]for i in range(n)if mv[f'{s}{k}_{i}']]for s in ['a','b']]for k in range(r)]
 linear=[variables[i]for i in range(n)if mv[f'c_{i}']];constant=mv[f'c_{n}'];actual=F.L.F if constant else 0
 for q in linear:actual^=values[q]
 for aa,bb in products:
  va=vb=0
  for q in aa:va^=values[q]
  for q in bb:vb^=values[q]
  actual^=va&vb
 if a.space:
  mask=coeff=goal=0
  for j,v in enumerate(remaining):
   if mv[f'o_{j}']:mask^=v['mask'];goal^=v['value'];coeff^=1<<j
  row=dict(old,mask=mask,output_coeff=coeff,pivot=(coeff&-coeff).bit_length()-1,value=hex(goal))
 else:row=dict(old)
 assert actual==goal,(hex(actual),hex(goal))
 row.update(products=products,linear=linear,constant=constant,rank=2*r,toffolis=r,variables=variables,method='SAT exact 256-row synthesis')
 report['certificate']=row;report['exact_256_addresses']=True
out.with_suffix('.json').write_text(json.dumps(report,indent=2))
z.Z3_del_context(ctx);z.Z3_del_config(cfg)
