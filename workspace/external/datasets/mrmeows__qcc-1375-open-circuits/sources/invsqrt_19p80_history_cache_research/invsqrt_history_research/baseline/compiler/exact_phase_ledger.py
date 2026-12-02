"""Exact full-domain Pauli-phase ledger with independent random HMR outcomes.

Classical predicates are Boolean polynomials in independent outcomes. This
supports nested phase-only blocks and conditional overwrites of measurement
slots; it does not treat an input-dependent quantum bit as a classical branch.
"""
from pathlib import Path
import sys
B=Path(__file__).resolve().parents[1]/'source/baseline'
sys.path[:0]=[str(B/'round6_root'),str(B/'radical_norm')]
import phase_cone as P
import borrow_allocator as BA
ZERO=frozenset();ONE=frozenset([frozenset()])
def pxor(a,b):return a^b
def pmul(a,b):
 out=set()
 for x in a:
  for y in b:
   z=x|y
   if z in out:out.remove(z)
   else:out.add(z)
 return frozenset(out)

def simulate(entry,lines):
 state=entry[:];bits={};counts={};phase={};stack=[];active=ONE
 def bit(b):
  if b not in bits:bits[b]=frozenset([frozenset([b+':external'])])
  return bits[b]
 def add(poly,v):
  for monomial in poly:phase[monomial]=phase.get(monomial,0)^v
 for line in lines:
  p=line.split();op=p[0];w=BA.qs(line)
  if op=='PUSH_CONDITION':
   stack.append((active,state[:]));active=pmul(active,bit(p[-1]));continue
  if op=='POP_CONDITION':
   previous,old=stack.pop();assert old==state,('non-closed conditional basis',line)
   active=previous;continue
  condition=pmul(active,bit(p[-1]))if' if 'in line else active
  if op=='HMR':
   b=p[2];serial=counts.get(b,0);counts[b]=serial+1
   outcome=frozenset([frozenset([f'{b}:{serial}'])]);old=bit(b)
   bits[b]=old^pmul(condition,old^outcome)
   add(pmul(condition,outcome),state[w[0]])
  elif op in ('NEG','Z','CZ','CCZ'):
   v=P.MASK
   for q in w:v&=state[q]
   add(condition,v)
  elif op=='BIT_INVERT':bits[p[1]]=bit(p[1])^condition
  elif op in ('BIT_STORE0','BIT_STORE1'):
   b=p[1];old=bit(b);value=ZERO if op=='BIT_STORE0'else ONE
   bits[b]=old^pmul(condition,old^value)
  if op in ('X','CX','CCX','CSWAP','SWAP','R','HMR'):
   assert ' if 'not in line,('conditional nonphase instruction',line)
   P.basis_step(state,line)
 assert not stack
 return state,{k:v for k,v in phase.items()if v}
