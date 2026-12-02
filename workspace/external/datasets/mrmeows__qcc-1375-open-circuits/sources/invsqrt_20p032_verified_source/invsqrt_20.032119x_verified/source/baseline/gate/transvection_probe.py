import json,itertools
D=json.load(open('invsqrt_work/gate/curvature_table.json'));tab=D['table'];n=8

def rank(a):
 piv={}
 for x in a:
  while x:
   b=x.bit_length()-1
   if b in piv:x^=piv[b]
   else:piv[b]=x;break
 return len(piv)
def functions(t,width=12):return [sum(((v>>b)&1)<<j for j,v in enumerate(t)) for b in range(width)]
def split(t,k):
 n=(len(t)-1).bit_length();idx=[i for i in range(n) if i!=k]
 a=[];b=[]
 for v in range(1<<(n-1)):
  ii=sum(((v>>l)&1)<<kk for l,kk in enumerate(idx));a.append(t[ii]);b.append(t[ii|(1<<k)])
 return a,b
for stride in [1,2,4,8]:
 tt=tab[::stride];nn=(len(tt)-1).bit_length();size=len(tt)//2
 affine=[(1<<size)-1]+[sum(((j>>k)&1)<<j for j in range(size)) for k in range(nn-1)]
 print('stride',stride,'inputs',nn)
 for k in range(nn):
  aa,bb=split(tt,k);f=functions(aa);g=functions(bb)
  print(' split',k,'ranks',rank(f+affine),rank(g+affine),'union',rank(f+g+affine),'delta',rank([x^y for x,y in zip(f,g)]))
