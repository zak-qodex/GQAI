"""Replace one-AND lookup leaves by a dirty-target multi-fanout Toffoli.
Supports complemented-address siblings and arbitrary affine target toggles.
No input-dependent measurements are introduced. Each replacement is proved by
its four-case Boolean truth table in the two controls, independent of the domain.
"""
from pathlib import Path
import argparse,json,re
from collections import Counter

def transform(lines):
 out=[];changes=[];i=0
 while i<len(lines):
  p=lines[i].split();match=None
  if len(p)==2 and p[0]=='R':
   t=p[1];j=i+1
   # At most two initial NOTs before this leaf's sole nonlinear operation.
   while j<min(i+4,len(lines)) and lines[j].split()[0]=='X':j+=1
   cc=lines[j].split() if j<len(lines) else []
   if len(cc)==4 and cc[0]=='CCX' and cc[-1]==t:
    a,b=cc[1:3];values={a:10,b:12,t:0};target_updates={};valid=True;gate_count=0
    j=i+1
    while j<len(lines):
     p=lines[j].split();op=p[0]
     if op=='X' and len(p)==2 and p[1] in values:values[p[1]]^=15
     elif op=='CCX' and len(p)==4 and p==cc and gate_count==0:
      values[t]^=values[a]&values[b];gate_count+=1
     elif op=='CX' and len(p)==3 and p[2]==t and p[1] in (a,b):values[t]^=values[p[1]]
     elif op=='CX' and len(p)==3 and p[1]==t and p[2] not in (a,b,t):target_updates[p[2]]=target_updates.get(p[2],0)^values[t]
     elif op=='HMR' and len(p)==3 and p[1]==t:
      fix=lines[j+1].split() if j+1<len(lines) else []
      if gate_count==1 and fix in (['CZ',a,b,'if',p[2]],['CZ',b,a,'if',p[2]]) and values[t]==(values[a]&values[b]):
       # m is disposable iff its next occurrence is a write.
       bit=p[2];disposable=True
       for later in lines[j+2:]:
        ll=later.split()
        if bit not in ll:continue
        disposable=(ll[0]=='HMR' and ll[2]==bit) or (ll[0] in ['BIT_STORE0','BIT_STORE1'] and ll[1]==bit)
        break
       if disposable:match=(j+2,a,b,t,values,target_updates)
      break
     else:break
     j+=1
  if match:
   end,a,b,t,vals,updates=match;new=[];products=[]
   for d,v in updates.items():
    c0=v&1;ca=((v>>1)&1)^c0;cb=((v>>2)&1)^c0;cab=((v>>3)&1)^c0^ca^cb
    if c0:new.append(f'X {d}')
    if ca:new.append(f'CX {a} {d}')
    if cb:new.append(f'CX {b} {d}')
    if cab:products.append(d)
   if products:
    pivot=products[0];others=products[1:]
    new.extend(f'CX {pivot} {d}' for d in others)
    new.append(f'CCX {a} {b} {pivot}')
    new.extend(f'CX {pivot} {d}' for d in others)
   if vals[a]!=10:
    assert vals[a]==5;new.append(f'X {a}')
   if vals[b]!=12:
    assert vals[b]==3;new.append(f'X {b}')
   changes.append({'start':i,'stop':end,'temp':t,'controls':[a,b],'outputs':updates,'product_outputs':products,'old_ops':end-i,'new_ops':len(new)})
   out.extend(new);i=end
  else:out.append(lines[i]);i+=1
 return out,changes

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');ar=p.parse_args()
 lines=Path(ar.input).read_text().splitlines();out,changes=transform(lines)
 Path(ar.output).write_text('\n'.join(out)+'\n');Path(ar.output+'.changes.json').write_text(json.dumps(changes,indent=2))
 print('changed',len(changes),'ops',len(lines),'->',len(out),'temps',Counter(c['temp'] for c in changes),'saved_toffoli',sum(not c['product_outputs'] for c in changes))
 import kickmix as km
 c=km.Circuit('\n'.join(out));c.to_file(str(Path(ar.output).with_suffix('.kmb')),format='kmb');print(c.num_qubits,c.operation_statistics())
