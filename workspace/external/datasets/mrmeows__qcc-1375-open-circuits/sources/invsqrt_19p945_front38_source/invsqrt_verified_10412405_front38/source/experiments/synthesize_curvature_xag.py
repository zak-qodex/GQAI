"""Exact 32-row XOR-AND synthesis of four coarse curvature outputs.

Uses the installed system Z3 C API. An UNKNOWN response is only a timeout.
No resource/quantum-circuit claim is made by this numerical synthesis program.
"""
from pathlib import Path
import argparse,ctypes as C,json,time,re
ap=argparse.ArgumentParser();ap.add_argument('--ands',type=int,default=8);ap.add_argument('--seed',type=int,default=91);ap.add_argument('--timeout',type=int,default=180000);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
B=Path(__file__).resolve().parents[1]/'baseline'
tab=json.loads((B/'gate/curvature_table.json').read_text());targets=[72,63,71,68]
truth=[sum(((tab['table'][x<<3]>>tab['outputs'].index(t))&1)<<x for x in range(32)) for t in targets]
inputs=[sum(((x>>j)&1)<<x for x in range(32)) for j in range(5)]
z=C.CDLL('/lib/x86_64-linux-gnu/libz3.so.4')
for name,args,ret in [('Z3_mk_config',[],C.c_void_p),('Z3_mk_context',[C.c_void_p],C.c_void_p),('Z3_eval_smtlib2_string',[C.c_void_p,C.c_char_p],C.c_char_p),('Z3_del_context',[C.c_void_p],None),('Z3_del_config',[C.c_void_p],None)]:
 f=getattr(z,name);f.argtypes=args;f.restype=ret
cfg=z.Z3_mk_config();ctx=z.Z3_mk_context(cfg)
def call(t):return z.Z3_eval_smtlib2_string(ctx,t.encode()).decode()
def xx(xs):
 if not xs:return '#x00000000'
 if len(xs)==1:return xs[0]
 return '(bvxor '+' '.join(xs)+')'
def parity(prefix,vs):return xx([f'(ite {prefix}_{j} {v} #x00000000)' for j,v in enumerate(vs)])
names=[];cmd=['(set-logic QF_BV)','(set-option :produce-models true)',f'(set-option :timeout {a.timeout})',f'(set-option :sat.random_seed {a.seed})',f'(set-option :smt.random_seed {a.seed})']
vs=[f'#x{v:08x}' for v in inputs]
for k in range(a.ands):
 for side in ['a','b']:
  ns=[f'{side}{k}_{j}' for j in range(len(vs))];names+=ns
  cmd += [f'(declare-const {n} Bool)'for n in ns]
  cmd += [f'(assert (or {" ".join(ns)}))']
  cmd +=[f'(define-fun {side}{k} () (_ BitVec 32) {parity(side+str(k),vs)})']
 # Symmetry: choose an ordering on the evaluated input functions. All nodes
 # in an XOR-AND minimal circuit can be chosen linearly independent.
 cmd +=[f'(assert (bvult a{k} b{k}))',f'(define-fun h{k} () (_ BitVec 32) (bvand a{k} b{k}))']
 cmd +=[f'(assert (distinct h{k} #x00000000 #xffffffff '+ ' '.join(vs)+'))']
 vs.append(f'h{k}')
for o,t in enumerate(truth):
 ns=[f'o{o}_{j}' for j in range(len(vs)+1)];names+=ns;cmd +=[f'(declare-const {n} Bool)'for n in ns]
 cmd +=[f'(assert (= {parity("o"+str(o),vs+["#xffffffff"])} #x{t:08x}))']
# A synthesized nonlinear node must be used somewhere downstream or by outputs.
for k in range(a.ands):
 ns=[f'{side}{q}_{5+k}'for q in range(k+1,a.ands)for side in ['a','b']]+[f'o{o}_{5+k}'for o in range(4)]
 cmd +=['(assert (or '+' '.join(ns)+'))']
script='\n'.join(cmd)+'\n';a.out.parent.mkdir(parents=True,exist_ok=True);a.out.with_suffix('.smt2').write_text(script+'(check-sat)\n')
print('MODEL',a.ands,'AND nodes',len(names),'selectors',list(map(hex,truth)),flush=True)
t0=time.monotonic();call(script);status=call('(check-sat)').strip();elapsed=time.monotonic()-t0;print('RESULT',status,elapsed,flush=True)
report={'status':status,'elapsed_seconds':elapsed,'and_nodes':a.ands,'targets':targets,'truth':[hex(x)for x in truth],'source':'gate/curvature_table.json; coarse address x<<3','seed':a.seed}
if status=='sat':
 model=call('(get-value ('+' '.join(names)+'))');a.out.with_suffix('.model').write_text(model)
 m={k:v=='true' for k,v in re.findall(r'\((\w+)\s+(true|false)\)',model)}
 vals=inputs.copy();network=[]
 for k in range(a.ands):
  forms=[];vv=[]
  for s in ['a','b']:
   form=[j for j in range(len(vals))if m[f'{s}{k}_{j}']];v=0
   for j in form:v^=vals[j]
   forms.append(form);vv.append(v)
  vals.append(vv[0]&vv[1]);network.append(forms)
 outputs=[]
 for o,t in enumerate(truth):
  form=[j for j in range(len(vals))if m[f'o{o}_{j}']];constant=m[f'o{o}_{len(vals)}'];v=0xffffffff if constant else 0
  for j in form:v^=vals[j]
  assert v==t
  outputs.append({'linear':form,'constant':constant})
 report.update(network=network,outputs=outputs,verified_all_32=True)
a.out.with_suffix('.json').write_text(json.dumps(report,indent=2));z.Z3_del_context(ctx);z.Z3_del_config(cfg)
