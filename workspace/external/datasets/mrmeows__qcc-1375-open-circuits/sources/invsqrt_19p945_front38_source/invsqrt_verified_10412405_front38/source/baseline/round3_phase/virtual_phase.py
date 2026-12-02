"""Single summed-word phase with physical shift2 and streamed virtual shift1."""
from fractions import Fraction
import re,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'phase'))
import rotation_calibration as RC

def build(word,flags,freshq,freshb,deltas):
 word=list(word);f0,f1,f2,f3=flags
 ext=[freshq,freshq+1];p=[freshq+2,freshq+3];w=word+ext
 out=[f'R q{q}' for q in ext+p];stages=[]
 for i in reversed(range(len(word))):
  a,c=w[i],w[i+2];zero=i+2>=len(word)
  if zero:out += [f'CCX q{f1} q{a} q{c}',f'CX q{c} q{a}']
  else:out += [f'CSWAP q{f1} q{a} q{c}']
  stages.append((a,c,zero))
 polys=[];nrot=36
 for j in range(nrot):
  cur=p[j%2];old=p[1-j%2];poly=[]
  if j<len(w):out.append(f'CX q{w[j]} q{cur}');poly.append([w[j]])
  for f,d in [(f2,4),(f3,8)]:
   terms=[w[k] for k in [j,j-d] if 0<=k<len(w)]
   if not terms:continue
   if len(terms)==2:out.append(f'CX q{terms[0]} q{terms[1]}')
   out.append(f'CCX q{f} q{terms[-1]} q{cur}')
   if len(terms)==2:out.append(f'CX q{terms[0]} q{terms[1]}')
   poly += [[f,q] for q in terms]
  polys.append(poly)
  angle=Fraction(2)**(j-35)+Fraction(deltas[j],1<<63)
  out += [f'X q{f0}',f'CSWAP q{f0} q{old} q{cur}',f'X q{f0}',
          f'Z_POW q{old} {RC.exponent_text(angle)}',f'HMR q{old} b{freshb+j}']
 out.append(f'HMR q{p[(nrot-1)%2]} b{freshb+nrot}')
 out += [f'CCX q{f0} q{f2} q{p[0]}',f'CCX q{f0} q{f3} q{p[1]}']
 for j,poly in enumerate(polys):
  for term in poly:out.append(('Z ' if len(term)==1 else 'CZ ')+' '.join('q'+str(q) for q in term)+f' if b{freshb+j}')
 for j,poly in enumerate(polys):
  out.append(f'BIT_INVERT b{freshb+j} if b{freshb+j+1}')
  for term in poly:
   if len(term)==1:out.append(f'CZ q{f0} q{term[0]} if b{freshb+j}')
   else:
    f,q=term;out.append(f'CZ q{p[0] if f==f2 else p[1]} q{q} if b{freshb+j}')
 m=freshb+nrot+1
 out += [f'HMR q{p[0]} b{m}',f'CZ q{f0} q{f2} if b{m}',f'HMR q{p[1]} b{m}',f'CZ q{f0} q{f3} if b{m}']
 for a,c,zero in reversed(stages):
  if zero:out += [f'CX q{c} q{a}',f'HMR q{c} b{m}',f'CZ q{f1} q{a} if b{m}']
  else:out.append(f'CSWAP q{f1} q{a} q{c}')
 return out
