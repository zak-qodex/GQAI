"""Exact XOR-lookup leaf optimization; fanout-conjugate a dirty output wire.
The transformation saves a clean product ancilla and keeps one Toffoli.
"""
from pathlib import Path
import argparse, json

def transform(lines, stop=6866):
 out=[]; changes=[];i=0
 while i<len(lines):
  p=lines[i].split()
  if i<stop and len(p)==2 and p[0]=='R' and i+1<len(lines):
   t=p[1]; c=lines[i+1].split()
   if len(c)==4 and c[0]=='CCX' and c[3]==t:
    a,b=c[1:3]; j=i+2; targets=[]
    while j<len(lines):
     q=lines[j].split()
     if len(q)==3 and q[0]=='CX' and q[1]==t and q[2] not in (t,a,b):targets.append(q[2]);j+=1
     else:break
    e=lines[j].split() if j<len(lines) else []
    fix=lines[j+1].split() if j+1<len(lines) else []
    if len(e)==3 and e[:2]==['HMR',t] and fix in (['CZ',a,b,'if',e[2]],['CZ',b,a,'if',e[2]]):
     # cancel duplicate fanouts first
     targets=[x for x in dict.fromkeys(targets) if targets.count(x)%2]
     if targets:
      anchor=targets[0]; rest=targets[1:]
      out.extend('CX '+anchor+' '+q for q in rest)
      out.append('CCX '+a+' '+b+' '+anchor)
      out.extend('CX '+anchor+' '+q for q in rest)
     changes.append({'start':i,'stop':j+2,'temp':t,'outputs':targets})
     i=j+2;continue
  out.append(lines[i]);i+=1
 return out,changes

def main():
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');p.add_argument('--stop',type=int,default=6866);a=p.parse_args()
 lines=Path(a.input).read_text().splitlines();out,changes=transform(lines,a.stop)
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.changes.json').write_text(json.dumps(changes,indent=2))
 print('changed',len(changes),'ops',len(lines),'->',len(out))
 try:
  import kickmix as km
  c=km.Circuit('\n'.join(out));c.to_file(str(Path(a.output).with_suffix('.kmb')));print(c.num_qubits,c.operation_statistics())
 except ImportError:pass
if __name__=='__main__':main()
