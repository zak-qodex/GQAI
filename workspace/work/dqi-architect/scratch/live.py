import sys, re, collections
# Live-qubit profile: a non-register qubit is live from its R to its last touch before next R (or end).
path=sys.argv[1]
lines=open(path).read().split('\n')
N=len(lines)
qre=re.compile(r'q(\d+)')
last_touch={}  # q -> index of last touch
start={}
intervals=[]
stack=[];stage_at=[None]*0
reg=set()
marks=[]
for i,l in enumerate(lines):
    if not l: continue
    op=l.split(' ',1)[0]
    if op=='APPEND_TO_REGISTER':
        reg.add(int(l.split()[1][1:])) if l.split()[1][0]=='q' else None; continue
    if op=='INFO_TAG':
        t=l.split('"')[1]
        if t.startswith('@enter:') and not stack: marks.append((i,t[7:]))
        if t.startswith('@enter:'): stack.append(t)
        elif t.startswith('@exit:'): stack.pop()
        continue
    qs=[int(x) for x in qre.findall(l)]
    if op=='R':
        q=qs[0]
        if q in start: intervals.append((start[q],last_touch[q]))
        start[q]=i; last_touch[q]=i
        continue
    for q in qs:
        if q not in start and q not in reg: start[q]=i
        if q in start: last_touch[q]=i
    if op=='HMR' and qs[0] in start:
        intervals.append((start[qs[0]],i)); del start[qs[0]]
for q in start: intervals.append((start[q],last_touch[q]))
ev=collections.Counter()
for a,b in intervals: ev[a]+=1; ev[b+1]-=1
cur=0; prof=[0]*(N+1)
for i in range(N+1):
    cur+=ev.get(i,0); prof[i]=cur
base=len(reg)
print('register qubits',base,'peak ancilla',max(prof))
marks.append((N,'END'))
for (a,name),(b,_) in zip(marks,marks[1:]):
    seg=prof[a:b]; pk=max(seg) if seg else 0
    print(f'{name:14s} ops {b-a:9d} peak {base+pk}  frac_at_peak_of_total(891) {sum(1 for x in seg if base+x>=891)/max(1,len(seg)):.4f} >=885 {sum(1 for x in seg if base+x>=885)/max(1,len(seg)):.4f}')
