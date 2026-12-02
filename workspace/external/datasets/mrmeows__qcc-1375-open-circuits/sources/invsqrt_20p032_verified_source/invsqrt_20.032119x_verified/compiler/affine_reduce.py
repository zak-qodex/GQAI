from pathlib import Path
import json,sys,time

def read(path):
 f=iter(map(int,Path(path).read_text().split()));n,a,o=next(f),next(f),next(f)
 def e():return [next(f)for _ in range(next(f))]
 return n,[(e(),e())for _ in range(a)],[e()for _ in range(o)]
def write(n,nodes,outs,path):
 def e(v):return ' '.join(map(str,[len(v),*v]))
 Path(path).write_text('\n'.join([f'{n} {len(nodes)} {len(outs)}',*[e(a)+' '+e(b)for a,b in nodes],*[e(a)for a in outs]])+'\n')
def run(src,dst,legal=False):
 t=time.monotonic();n,nodes,outs=read(src);assert n<=22
 if n<=12:
  vals=[(1<<(1<<n))-1]+[sum(1<<x for x in range(1<<n)if x>>i&1)for i in range(n)]
 else:
  import numpy as np
  nvals=3133453 if legal else 1<<n
  xs=np.arange(nvals,dtype=np.uint32)
  vals=[((1<<nvals)-1)^(1 if legal else 0)]+[int.from_bytes(np.packbits((xs>>i)&1,bitorder='little').tobytes(),'little') for i in range(n)]
  if legal: vals=[v & vals[0]for v in vals]
 repl=[1<<i for i in range(n+1)];bas={};out=[];removed=[]
 def reduce(v,c):
  while v:
   k=v.bit_length()-1
   if k not in bas:return v,c
   u,d=bas[k];v^=u;c^=d
  return v,c
 for i,v in enumerate(vals):
  u,c=reduce(v,1<<i)
  assert u
  bas[u.bit_length()-1]=(u,c)
 def evale(e):
  r=0
  for i in e:r^=vals[i]
  return r
 def sub(e):
  r=0
  for i in e:r^=repl[i]
  return r
 for j,(a,b)in enumerate(nodes):
  v=evale(a)&evale(b);vals.append(v)
  u,c=reduce(v,0)
  if not u:repl.append(c);removed.append(j);print('removed',j,'count',len(removed),flush=True)
  else:
   out.append((sub(a),sub(b)));index=n+len(out);repl.append(1<<index);bas[u.bit_length()-1]=(u,c^(1<<index))
 masklist=lambda x:[i for i in range(x.bit_length())if x>>i&1]
 newnodes=[(masklist(a),masklist(b))for a,b in out];newouts=[masklist(sub(a))for a in outs]
 nv=vals[:n+1]
 def ev(e,v):
  x=0
  for i in e:x^=v[i]
  return x
 for a,b in newnodes:nv.append(ev(a,nv)&ev(b,nv))
 assert [ev(e,vals)for e in outs]==[ev(e,nv)for e in newouts]
 write(n,newnodes,newouts,dst)
 info=dict(source=str(src),output=str(dst),n=n,legal_only=bool(legal),exact_boolean_output_equality=True,checked_inputs=3133452 if legal else 1<<n,old_ands=len(nodes),new_ands=len(newnodes),removed=removed,seconds=time.monotonic()-t)
 Path(str(dst)+'.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(info))
if __name__=='__main__':run(sys.argv[1],sys.argv[2],'--legal' in sys.argv[3:])
