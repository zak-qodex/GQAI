import sys, collections
# Toffoli counts per mark path (depth-limited) from a kmx file
depth=int(sys.argv[2]) if len(sys.argv)>2 else 2
stack=[]; cnt=collections.Counter(); order=[]
live=0; peak=0
TOF={'CCX','CCZ','CSWAP'}
seq=[]  # sequence of top-level segments
cur=None
for line in open(sys.argv[1]):
    op=line.split(' ',1)[0]
    if op=='INFO_TAG':
        tag=line.split('"')[1]
        if tag.startswith('@enter:'): stack.append(tag[7:])
        elif tag.startswith('@exit:'): stack.pop()
        key='/'.join(stack[:depth])
        if not seq or seq[-1][0]!=key: seq.append([key,0])
        continue
    if op in TOF:
        key='/'.join(stack[:depth]); cnt[key]+=1
        if not seq or seq[-1][0]!=key: seq.append([key,0])
        seq[-1][1]+=1
for k,v in sorted(cnt.items(), key=lambda kv:-kv[1])[:60]: print(f'{v:8d} {k}')
print('total',sum(cnt.values()))
# compress top-level sequence
print('--- sequence (depth-1 runs)')
runs=[]
for k,v in seq:
    top=k.split('/')[0]
    if runs and runs[-1][0]==top: runs[-1][1]+=v
    else: runs.append([top,v])
for k,v in runs[:200]: 
    if v: print(f'{v:8d} {k}')
