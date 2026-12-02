"""Commute repeated Toffoli products through Clifford gates and combine fanouts.
The pass proves identities over arbitrary states. Measurement/phase/control
boundaries stop commuting whenever the propagated target vector touches them.
"""
from pathlib import Path
import re,argparse,json

def split(line):
 p=line.split();return p[0],list(map(int,re.findall(r'\bq(\d+)\b',line)))

def quad_lin(a,b,n):
 ac=a>>n&1;bc=b>>n&1;am=a&((1<<n)-1);bm=b&((1<<n)-1)
 lin=(am&bm)^(bm if ac else 0)^(am if bc else 0)^((1<<n) if ac and bc else 0)
 av=[i for i in range(n) if am>>i&1];bv=[i for i in range(n) if bm>>i&1];quad=0
 for i in av:
  for j in bv:
   if i!=j:quad^=1<<(min(i,j)*n+max(i,j))
 return quad,lin

def linear_transvection(v,ell,n):
 if not v:return []
 assert (v&ell).bit_count()%2==0
 ts=[i for i in range(n) if v>>i&1];t=ts[0];rest=ts[1:]
 out=[f'CX q{t} q{u}' for u in rest]
 out.extend(f'CX q{u} q{t}' for u in range(n) if u!=t and ell>>u&1)
 if ell>>n&1:out.append(f'X q{t}')
 out.extend(f'CX q{t} q{u}' for u in reversed(rest))
 return out

def product_fanout(c,d,v,n):
 if not v:return []
 assert not(v&((1<<c)|(1<<d)))
 ts=[i for i in range(n) if v>>i&1];t=ts[0];rest=ts[1:]
 return [f'CX q{t} q{u}' for u in rest]+[f'CCX q{c} q{d} q{t}']+[f'CX q{t} q{u}' for u in reversed(rest)]

def factor_quad(quad,n):
 if not quad:return 0,0
 bit=(quad&-quad).bit_length()-1;i,j=divmod(bit,n)
 def col(k):
  return sum(((quad>>(min(k,l)*n+max(k,l)))&1)<<l for l in range(n) if l!=k)
 u,w=col(j),col(i)
 if quad_lin(u,w,n)[0]==quad:return u,w
 return None

def parity_product(v,u,w,n):
 ts=[i for i in range(n) if v>>i&1];t=ts[0];rest=ts[1:]
 assert not((u&v).bit_count()%2 or (w&v).bit_count()%2)
 u&=~(1<<t);w&=~(1<<t)
 # Replace the second form with its XOR with the first if required, so
 # the two parity accumulators can be created without extra qubits.
 aa=(u&-u).bit_length()-1;extra=0
 if w>>aa&1:w^=u;extra=u
 bb=(w&-w).bit_length()-1
 ops=[f'CX q{t} q{r}' for r in rest]
 basis=[f'CX q{i} q{aa}' for i in range(n) if i!=aa and u>>i&1]
 basis += [f'CX q{i} q{bb}' for i in range(n) if i!=bb and w>>i&1]
 ops+=basis+[f'CCX q{aa} q{bb} q{t}']+list(reversed(basis))
 if extra:ops.extend(f'CX q{i} q{t}' for i in range(n) if extra>>i&1)
 ops.extend(f'CX q{t} q{r}' for r in reversed(rest))
 return ops

def transform(lines):
 n=1+max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))))
 changes=[]
 while True:
  parsed=[split(l) for l in lines]
  found=False
  for i,(op,qs) in enumerate(parsed):
   if op!='CCX' or ' if ' in lines[i]:continue
   c,d,t=qs;A=1<<c;B=1<<d;v=1<<t
   for j in range(i+1,len(lines)):
    op,qq=parsed[j]
    if op in ['PUSH_CONDITION','POP_CONDITION']:break
    if op=='CCX':
     ac,bc,at=qq
     if v&((1<<ac)|(1<<bc)):break
     quad,lin=quad_lin(A,B,n)
     if quad==(1<<(min(ac,bc)*n+max(ac,bc))):
      assert not ((A&v).bit_count()%2 or (B&v).bit_count()%2)
      assert not (lin&v).bit_count()%2
      new=linear_transvection(v,lin,n)+product_fanout(ac,bc,v^(1<<at),n)
      changes.append({'first':i,'second':j,'old':[lines[i],lines[j]],'new':new,'distance':j-i})
      lines=lines[:i]+lines[i+1:j]+new+lines[j+1:]
      found=True;break
     if v==(1<<at):
      qsum=quad^(1<<(min(ac,bc)*n+max(ac,bc)))
      factors=factor_quad(qsum,n)
      if factors is not None:
       u,w=factors
       if qsum:new=linear_transvection(v,lin^(u&w),n)+parity_product(v,u,w,n)
       else:new=linear_transvection(v,lin,n)
       changes.append({'first':i,'second':j,'old':[lines[i],lines[j]],'new':new,'distance':j-i,'kind':'rank_two_sum'})
       lines=lines[:i]+lines[i+1:j]+new+lines[j+1:]
       found=True;break
     if (A|B)>>at&1:break
    elif op=='CX':
     ac,at=qq
     if v>>ac&1:v^=1<<at
     if A>>at&1:A^=1<<ac
     if B>>at&1:B^=1<<ac
    elif op=='X':
     at=qq[0]
     if A>>at&1:A^=1<<n
     if B>>at&1:B^=1<<n
    elif op=='SWAP':
     ac,at=qq
     forname=[]
     if (v>>ac^v>>at)&1:v^=(1<<ac)|(1<<at)
     if (A>>ac^A>>at)&1:A^=(1<<ac)|(1<<at)
     if (B>>ac^B>>at)&1:B^=(1<<ac)|(1<<at)
    elif op in ['R','HMR']:
     if (v|A|B)>>qq[0]&1:break
    elif op in ['Z','CZ','CCZ','Z_POW']:
     if any(v>>q&1 for q in qq):break
    elif op in ['BIT_INVERT','BIT_STORE0','BIT_STORE1','INFO_TAG']:
     pass
    else:break
   if found:break
  if not found:break
 return lines,changes

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');a=p.parse_args()
 out,changes=transform(Path(a.input).read_text().splitlines())
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.changes.json').write_text(json.dumps(changes,indent=2))
 print('merged',len(changes),'ops',len(out))
 import kickmix as km
 c=km.Circuit('\n'.join(out));c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print(c.num_qubits,c.operation_statistics())
