import sys
sys.path.insert(0,'work/lazy-audit')
from inv_skel import parse
lines=open('work/minrank/cand/t1.kmx').read().splitlines()
ins=parse(lines)
h=24160; bit=415; stack=[]
for j in range(h+1, 24345):
    o,q,b,c=ins[j]
    if o=='PUSH_CONDITION':
        d = c == bit or (stack and stack[-1]); print(j+1, c, repr(d), stack[-3:]); stack.append(d)
    elif o=='POP_CONDITION':
        if stack: stack.pop()
        else: print('unmatched pop', j+1)
