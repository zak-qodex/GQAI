import sys, re, collections
# static count of toffoli-like ops by top-level mark; conditioned ops counted separately
stack=[]; cnt=collections.Counter(); cond=collections.Counter(); depth=0
for line in open(sys.argv[1]):
    t=line.split()
    if not t: continue
    op=t[0]
    if op=='INFO_TAG':
        tag=line.split('"')[1]
        if tag.startswith('@enter:'): stack.append(tag[7:])
        elif tag.startswith('@exit:'): stack.pop()
        continue
    if op=='PUSH_CONDITION': depth+=1; continue
    if op=='POP_CONDITION': depth-=1; continue
    key=stack[0] if stack else '-'
    if op in('CCX','CCZ','CSWAP'):
        (cond if depth else cnt)[key]+=1
    if op=='Z_POW': cnt['zpow:'+key]+=1
for k,v in cnt.items(): print(f'{k:20s} {v:6d}  cond {cond[k]}')
print('total',sum(v for k,v in cnt.items() if not k.startswith('zpow')))
