"""Exact multi-output lookup with a bounded live monomial frontier.
Enumerate high-variable monomials independently; stream the low-variable
polynomial into output wires, with dirty-output terminal products. Erase
saved high products by an outcome-controlled phase circuit.
"""
from pathlib import Path
import json,argparse

class Emitter:
 def __init__(self,outputs,table,high):
  self.out=[];self.outputs=outputs;self.table=table;self.high=high;self.n=8-high
  self.free=[59,63,68,71,72,75];self.used=[];self.peak=0
  self.coeff=table[:]
  for i in range(8):
   for mask in range(256):
    if mask>>i&1:self.coeff[mask]^=self.coeff[mask^(1<<i)]
 def emit(self,s):self.out.append(s)
 def alloc(self):
  q=self.free.pop(0);self.used.append(q);self.peak=max(self.peak,len(self.used));self.emit(f'R q{q}');return q
 def release(self,q):self.used.remove(q);self.free.append(q);self.free.sort()
 def and_(self,a,b):
  q=self.alloc();self.emit(f'CCX q{a} q{b} q{q}');return q
 def unand(self,a,b,q):
  self.emit(f'HMR q{q} b0');self.emit(f'CZ q{a} q{b} if b0');self.release(q)
 def terms(self,mask):return [q for j,q in enumerate(self.outputs) if self.coeff[mask]>>j&1 and q!=40]
 def fanout(self,c,terms):
  for q in terms:self.emit(f'CX q{c} q{q}')
 def leaf(self,a,b,terms):
  if not terms:return
  p,*rest=terms
  for q in rest:self.emit(f'CX q{p} q{q}')
  self.emit(f'CCX q{a} q{b} q{p}')
  for q in rest:self.emit(f'CX q{p} q{q}')
 def walk(self,parent,mask,nextvar):
  for i in range(nextvar,self.n):
   nm=mask|(1<<i); terms=self.terms(nm); x=14+i
   if parent is None:self.fanout(x,terms);self.walk(x,nm,i+1)
   elif i==self.n-1:self.leaf(parent,x,terms)
   else:
    q=self.and_(parent,x);self.fanout(q,terms);self.walk(q,nm,i+1);self.unand(parent,x,q)
 def highproduct(self,reg):
  if len(reg)==1:return reg[0]
  prev=reg[0];chain=[]
  for r in reg[1:]:
   q=self.and_(prev,r);chain.append((prev,r,q));prev=q
  for a,b,q in reversed(chain[:-1]):self.unand(a,b,q)
  return prev
 def erase_high(self,reg,q):
  if len(reg)==1:return
  self.emit(f'HMR q{q} b1000');self.release(q)
  self.emit('PUSH_CONDITION if b1000')
  prev=reg[0];chain=[]
  for r in reg[1:-1]:
   t=self.and_(prev,r);chain.append((prev,r,t));prev=t
  self.emit(f'CZ q{prev} q{reg[-1]}')
  for a,b,t in reversed(chain):self.unand(a,b,t)
  self.emit('POP_CONDITION')
 def build(self):
  for q in self.terms(0):self.emit(f'X q{q}')
  self.walk(None,0,0)
  for h in range(1,1<<self.high):
   reg=[14+self.n+i for i in range(self.high) if h>>i&1]
   p=self.highproduct(reg);mask=h<<self.n
   self.fanout(p,self.terms(mask));self.walk(p,mask,0);self.erase_high(reg,p)
  # q40 is the lookup's constant high-word bit, initialized just before use.
  j=self.outputs.index(40)
  assert all(t>>j&1 for t in self.table)
  self.emit('X q40')
  assert not self.used
  return self.out

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--high',type=int,default=4);a=ap.parse_args()
 d=json.loads(Path(__file__).with_name('qrom1_table.json').read_text());g=Emitter(d['outputs'],d['table'],a.high);repl=g.build()
 lines=Path(a.input).read_text().splitlines();out=lines[:d['start']]+repl+lines[d['stop']:]
 Path(a.output).write_text('\n'.join(out)+'\n')
 import kickmix as km
 c=km.Circuit('\n'.join(out));c.to_file(str(Path(a.output).with_suffix('.kmb')))
 print('lookup temp peak',g.peak,'Q',c.num_qubits,c.operation_statistics(),'ops',len(c))
 Path(a.output+'.lookup.kmx').write_text('\n'.join(repl)+'\n')
