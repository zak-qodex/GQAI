#!/usr/bin/env python3
"""Replace a clean-AND controlled-S gadget by its exact three-T parity form.

Original: compute ab in t, apply S(t), erase t by HMR and CZ phase repair.
Replacement phase exponent is (a+b-(a xor b))/4 = ab/2 half-turns.
It saves one CCX while adding three T gates: C decreases by 1/4.
"""
from pathlib import Path
import argparse
import kickmix as km

def transform(text):
 lines=text.splitlines(); out=[]; matches=[]; i=0
 while i<len(lines):
  if i+7<len(lines) and lines[i].startswith('R q'):
   tok=lines[i+1].split()
   if len(tok)==4 and tok[0]=='CCX' and tok[3]==lines[i].split()[1]:
    a,b,t=tok[1:]; hm=lines[i+3].split()
    if (lines[i+2]==f'Z_POW {t} 0.5' and len(hm)==3 and hm[:2]==['HMR',t]
        and lines[i+4]==f'PUSH_CONDITION if {hm[2]}' and lines[i+5]==f'CZ {a} {b}'
        and lines[i+6]=='POP_CONDITION'):
     out.extend([f'Z_POW {a} 0.25',f'Z_POW {b} 0.25',f'CX {a} {b}',f'Z_POW {b} -0.25',f'CX {a} {b}'])
     matches.append(i+1); i+=7; continue
  out.append(lines[i]); i+=1
 return '\n'.join(out)+'\n',matches
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');a=p.parse_args()
 c=km.Circuit.from_file(a.input); text=str(c); text,m=transform(text)
 if not m: raise RuntimeError('No controlled-S gadget found')
 c2=km.Circuit(text); c2.to_file(a.output,format='kmb')
 print('Replaced controlled-S gadgets at text lines',m)
 print('Before',c.operation_statistics());print('After',c2.operation_statistics())
