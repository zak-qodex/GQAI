#!/usr/bin/env python3
"""Cache exact AND functions across closed nested/sibling repair scopes.

The first use is an existing CCX in the common scope. Subsequent CCX or CCZ
uses may be inside descendants. Erasure is in the same common scope, after
all descendant repairs close, and has an exact full-domain free quadratic correction.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,re,sys,time
from collections import defaultdict
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['round6_root','radical_norm','official/kickmix']]
import phase_cone as P
import borrow_allocator as B
import kickmix as km
BRE=re.compile(r'\bb(\d+)\b')

def initial(n):
 x=np.arange(1,P.N+1,dtype=np.uint32);q=[0]*n
 for i in range(22):q[i]=int.from_bytes(np.packbits(((x>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 return q

def analyze(lines):
 n=max(P.qs('\n'.join(lines)))+1;q=initial(n);init=q.copy();groups=defaultdict(list);stack=[];contexts=[];matching={}
 for i,l in enumerate(lines):
  ctx=tuple(s[0]for s in stack);contexts.append(ctx);op=l.split()[0];w=P.qs(l)
  if op=='CCX':
   assert' if 'not in l
   f=q[w[0]]&q[w[1]]
   if f not in [0,P.MASK]:groups[f].append(dict(line=i,controls=w[:2],target=w[2],op=op,context=ctx,extra_if=False))
  elif op=='CCZ':
   for aa,bb in [(0,1),(0,2),(1,2)]:
    f=q[w[aa]]&q[w[bb]]
    if f in groups:groups[f].append(dict(line=i,controls=[w[aa],w[bb]],target=w[3-aa-bb],op=op,context=ctx,extra_if=' if 'in l))
  if op=='PUSH_CONDITION':stack.append((i,q.copy()))
  elif op=='POP_CONDITION':
   s,old=stack.pop();assert old==q,('Non-closed conditional scope',s,i);matching[s]=i
  else:
   assert not(' if 'in l and op in ['X','CX','CCX','SWAP','CSWAP','HMR','R']),('Conditional basis op',i)
   P.basis_step(q,l)
 assert q==init and not stack
 active=set(range(22));pre=[];count=[]
 for l in lines:
  pre.append(len(active))
  if not l.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')):active.update(P.qs(l))
  count.append(len(active))
  if l.startswith('HMR '):active.remove(P.qs(l)[0])
 pre.append(len(active));contexts.append(())
 return groups,contexts,matching,n,pre,count

def candidates(lines,groups,contexts,matching,pre,count,cap):
 out=[];seen=set()
 for group,(f,uses)in enumerate(groups.items()):
  for ai,a in enumerate(uses):
   if a['op']!='CCX':continue
   ac=a['context'];k=len(ac)
   for b in uses[ai+1:]:
    bc=b['context']
    if bc[:k]!=ac:continue
    end=b['line']+1 if bc==ac else matching[bc[k]]+1
    if contexts[end]!=ac:continue
    if max(count[a['line']:end],default=cap)>=cap or pre[end]>=cap:continue
    chosen=[u for u in uses[ai:]if u['line']<end and u['context'][:k]==ac]
    # Only one factorization can replace any one CCZ operation.
    byline={u['line']:u for u in chosen};chosen=list(byline.values())
    if len(chosen)<2:continue
    key=(a['line'],end,tuple(u['line']for u in chosen))
    if key in seen:continue
    seen.add(key)
    weight=sum(2**(-len(u['context'])-int(u['extra_if']))for u in chosen[1:])
    out.append(dict(s=a['line'],e=end,group=group,first=a,uses=chosen,context=list(ac),weight=weight,cleanup_options=[a['controls'],b['controls']]))
 return out

def prove_endpoints(lines,groups,cs,n,quadratic=True):
 funcs=list(groups);at=defaultdict(list)
 for c in cs:at[c['e']].append(c)
 q=initial(n);init=q.copy();stack=[];valid=[]
 sample=np.unique(np.r_[np.arange(4096),np.random.default_rng(71464).integers(0,P.N,size=4096)])
 for i in range(len(lines)+1):
  for c in at[i]:
   f=funcs[c['group']]
   for a,b in c['cleanup_options']:
    if q[a]&q[b]==f:
     c['erase_controls']=[a,b];c['erase_terms']=[(a,b)];c['product_sha256']=hashlib.sha256(f.to_bytes((P.N+7)//8,'little')).hexdigest();valid.append(c);break
   else:
    if quadratic:
     terms,proof=P.Q.solve_value(q,{w for w,v in enumerate(q)if v},f,[],sample)
     if terms is not None:
      c['erase_terms']=terms;c['erase_proof']=proof;c['product_sha256']=hashlib.sha256(f.to_bytes((P.N+7)//8,'little')).hexdigest();valid.append(c)
      print('QUADRATIC_ERASE',c['s'],c['e'],'uses',len(c['uses']),'terms',len(terms),flush=True)
  if i==len(lines):break
  l=lines[i]
  if l.startswith('PUSH_CONDITION'):stack.append(q.copy())
  elif l.startswith('POP_CONDITION'):assert q==stack.pop()
  else:P.basis_step(q,l)
 assert q==init and not stack
 return valid

def select(cs,pre,count,cap):
 if not cs:return[]
 rows=[];limits=[];seen=set()
 points=sorted(set([c['s']for c in cs]+[c['e']for c in cs]+[i for i in range(1,len(count))if count[i]!=count[i-1]]))
 for p in points:
  active=tuple(i for i,c in enumerate(cs)if c['s']<=p<c['e'])
  if active:
   key=(active,cap-count[p])
   if key not in seen:seen.add(key);rows.append(active);limits.append(cap-count[p])
  ending=tuple(i for i,c in enumerate(cs)if c['s']<p<=c['e'])
  if ending:
   key=(ending,cap-pre[p])
   if key not in seen:seen.add(key);rows.append(ending);limits.append(cap-pre[p])
 gates=defaultdict(set)
 for j,c in enumerate(cs):
  for u in c['uses']:gates[u['line']].add(j)
 for inds in gates.values():
  if len(inds)>1:rows.append(tuple(inds));limits.append(1)
 mat=lil_matrix((len(rows),len(cs)),dtype=float)
 for i,inds in enumerate(rows):mat[i,list(inds)]=1
 result=milp(-np.array([c['weight']for c in cs]),integrality=np.ones(len(cs)),bounds=Bounds(0,1),constraints=LinearConstraint(mat.tocsc(),-np.inf,np.array(limits)),options={'time_limit':30})
 assert result.x is not None,result
 return[c for c,v in zip(cs,result.x)if v>.5]

def transform(lines,chosen,n):
 starts={c['s']:c for c in chosen};uses={u['line']:(c,u)for c in chosen for u in c['uses']};ends=defaultdict(list)
 fresh_b=1+max(map(int,BRE.findall('\n'.join(lines))),default=-1)
 for i,c in enumerate(chosen):c['temp']=n+i;c['fresh_bit']=fresh_b+i;ends[c['e']].append(c)
 out=[]
 for i in range(len(lines)+1):
  for c in ends[i]:
   t=c['temp'];b=c['fresh_bit'];out.append(f'HMR q{t} b{b}')
   for term in c['erase_terms']:
    out.append(('NEG'if not term else('Z'if len(term)==1 else'CZ')+' '+' '.join(f'q{q}'for q in term))+f' if b{b}')
  if i==len(lines):break
  l=lines[i]
  if i in starts:
   c=starts[i];a,d=c['first']['controls'];out +=[f'R q{c["temp"]}',f'CCX q{a} q{d} q{c["temp"]}']
  if i in uses:
   c,u=uses[i];suffix=l[l.index(' if '):]if' if 'in l else''
   out.append(f'{"CX"if u["op"]=="CCX"else"CZ"} q{c["temp"]} q{u["target"]}'+suffix)
  else:out.append(l)
 return out

def replay_certificate(lines,certificate):
 """Verify selected identities only; no candidate enumeration or MILP."""
 import copy
 chosen=copy.deepcopy(certificate['selected'])
 n=max(P.qs('\n'.join(lines)))+1;q=initial(n);init=q.copy();stack=[];stored={};verified=[]
 starts={c['s']:j for j,c in enumerate(chosen)};ends=defaultdict(list);uses={}
 for j,c in enumerate(chosen):
  assert c['s']<c['e'] and c['uses'][0]['line']==c['s']
  ends[c['e']].append(j)
  for u in c['uses']:
   assert u['line']not in uses,'A source gate was selected twice'
   uses[u['line']]=(j,u)
 for i in range(len(lines)+1):
  context=tuple(x[0]for x in stack)
  for j in ends[i]:
   c=chosen[j];assert context==tuple(c['context']),('Wrong erase scope',i)
   value=0
   for term in c['erase_terms']:
    assert len(term)<=2 and len(set(term))==len(term)
    v=P.MASK
    for w in term:v &= q[w]
    value ^= v
   assert value==stored[j],('Wrong quadratic erase phase',j,i)
   digest=hashlib.sha256(value.to_bytes((P.N+7)//8,'little')).hexdigest()
   assert digest==c['product_sha256']
   verified.append(dict(index=j,first=c['s'],erase=i,uses=len(c['uses']),common_context=list(context),full_domain_inputs=P.N,product_sha256=digest,quadratic_terms=c['erase_terms']))
  if i==len(lines):break
  l=lines[i];op=l.split()[0];w=P.qs(l)
  if i in starts:
   j=starts[i];c=chosen[j]
   assert op=='CCX'and' if 'not in l and context==tuple(c['context'])
   assert w==c['first']['controls']+[c['first']['target']]
   stored[j]=q[w[0]]&q[w[1]]
  if i in uses:
   j,u=uses[i];assert op==u['op']and context==tuple(u['context'])
   assert context[:len(chosen[j]['context'])]==tuple(chosen[j]['context'])
   assert sorted(w)==sorted(u['controls']+[u['target']])
   assert op!='CCX'or w==u['controls']+[u['target']]
   assert (' if 'in l)==u['extra_if']
   aa,bb=u['controls'];assert q[aa]&q[bb]==stored[j],('Product mismatch',j,i)
  if op=='PUSH_CONDITION':stack.append((i,q.copy()))
  elif op=='POP_CONDITION':
   begin,old=stack.pop();assert old==q,('Source conditional basis not closed',begin,i)
  else:
   assert not(' if 'in l and op in ['X','CX','CCX','SWAP','CSWAP','HMR','R'])
   P.basis_step(q,l)
 assert q==init and not stack and len(verified)==len(chosen)
 fresh_b=1+max(map(int,BRE.findall('\n'.join(lines))),default=-1)
 for j,c in enumerate(chosen):assert c['temp']==n+j and c['fresh_bit']==fresh_b+j
 return chosen,n,verified

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=ROOT/'round7_root/sparse64_cached_conjugated.kmx');ap.add_argument('--output',type=Path,default=ROOT/'round7_phase/cross_cached64_quad');ap.add_argument('--cap',type=int,default=64);ap.add_argument('--certificate',type=Path);a=ap.parse_args();started=time.monotonic()
 source=a.input.read_text();lines=source.splitlines();replay_proof=None;certificate=None
 if a.certificate:
  certificate=json.loads(a.certificate.read_text())
  assert hashlib.sha256(source.encode()).hexdigest()==certificate['source_sha256'],'Certificate source hash mismatch'
  chosen,n,replay_proof=replay_certificate(lines,certificate);cs=[None]*certificate['candidate_windows']
  print('CERTIFICATE_REPLAY',len(chosen),'all_inputs',P.N,'seconds',time.monotonic()-started,flush=True)
 else:
  groups,contexts,matching,n,pre,count=analyze(lines)
  print('ANALYZED','groups',len(groups),'uses',sum(map(len,groups.values())),'peak',max(count),'seconds',time.monotonic()-started,flush=True)
  cs=candidates(lines,groups,contexts,matching,pre,count,a.cap);print('WINDOWS',len(cs),flush=True)
  cs=prove_endpoints(lines,groups,cs,n);print('EXACT_CLEANUP',len(cs),flush=True)
  chosen=select(cs,pre,count,a.cap);print('SELECTED',len(chosen),'expected',sum(c['weight']for c in chosen),flush=True)
 raw=transform(lines,chosen,n);assert max(B.live_count(raw))<=a.cap
 out,alloc=B.recolor(raw);text='\n'.join(out)+'\n';c=km.Circuit(text);s=c.operation_statistics();assert c.num_qubits<=a.cap
 a.output.with_suffix('.logical.kmx').write_text('\n'.join(raw)+'\n');a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
 report=dict(source=str(a.input.relative_to(ROOT))if a.input.is_relative_to(ROOT)else str(a.input),source_sha256=hashlib.sha256(source.encode()).hexdigest(),Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),candidate_windows=len(cs),cache_count=len(chosen),expected_mean_toffoli_savings=sum(c['weight']for c in chosen),selected=chosen,allocation=alloc,full_domain_inputs=P.N,proof='All uses are the same exact full-domain AND function. The producer and erase are in the identical common predicate scope, and every reused gate is in that scope or a nested descendant. Every nested source scope is basis-closed. The recorded free quadratic phase reproduces the cached function at the common exit regardless of nested outcomes. Each fresh HMR is followed by that exact NEG/Z/CZ repair under its fresh outcome, which has no other readers. Existing per-gate classical suffixes and stack scopes are preserved.',kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),seconds=time.monotonic()-started)
 if certificate is not None:
  assert report['kmb_sha256']==certificate['kmb_sha256'],'Replayed circuit bytes differ from frozen certificate'
  report['replay_certificate_sha256']=hashlib.sha256(a.certificate.read_bytes()).hexdigest();report['replay_checks']=replay_proof
 a.output.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n')
 print('RESULT',json.dumps({k:v for k,v in report.items()if k not in ['selected','allocation']}),flush=True)
if __name__=='__main__':main()
