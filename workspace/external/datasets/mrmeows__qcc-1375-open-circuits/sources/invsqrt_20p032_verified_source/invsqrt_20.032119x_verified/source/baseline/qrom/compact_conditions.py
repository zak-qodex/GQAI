"""Fold one-instruction classical condition blocks; exactly preserves gates."""
from pathlib import Path
import argparse

def transform(lines):
 out=[];i=0;changed=0
 while i<len(lines):
  p=lines[i].split()
  if len(p)==3 and p[:2]==['PUSH_CONDITION','if'] and i+2<len(lines) and lines[i+2]=='POP_CONDITION':
   op=lines[i+1]
   if op.split()[0] in ('X','CX','CCX','Z','CZ','CCZ','Z_POW','SWAP','CSWAP','R','HMR') and ' if ' not in op:
    out.append(op+' if '+p[2]);i+=3;changed+=1;continue
  out.append(lines[i]);i+=1
 return out,changed
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');a=p.parse_args()
 lines=Path(a.input).read_text().splitlines();out,n=transform(lines)
 Path(a.output).write_text('\n'.join(out)+'\n');print('folded',n,'ops',len(lines),'->',len(out))
 import kickmix as km
 c=km.Circuit('\n'.join(out));c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb')
