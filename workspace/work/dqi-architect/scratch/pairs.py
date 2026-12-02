import sys, re, collections
# Find CCX(a,b,t) ... CCX(a,b,t) pairs with no writes to a,b,t in between (t only read), and t fresh (after R) before the first.
qre=re.compile(r'q(\d+)')
ver=collections.defaultdict(int); fresh={}  # fresh[q]=True right after R
pending={}  # t -> (a,b,ver_a,ver_b,ver_t,was_fresh,line)
stack=[]; cnt=collections.Counter(); cnt_any=collections.Counter()
cond=0
WRITE_LAST={'CX','CCX','X','NEG'}
for i,l in enumerate(open(sys.argv[1])):
    sp=l.split()
    if not sp: continue
    op=sp[0]
    if op=='INFO_TAG':
        t=l.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
        continue
    if op=='PUSH_CONDITION': cond+=1; continue
    if op=='POP_CONDITION': cond-=1; continue
    qs=[int(x) for x in qre.findall(l.split(' if ')[0])]
    if op=='R':
        ver[qs[0]]+=1; fresh[qs[0]]=True; pending.pop(qs[0],None); continue
    if op=='CCX' and ' if ' not in l and cond==0:
        a,b,t=qs
        key=(min(a,b),max(a,b))
        p=pending.get(t)
        if p and p[0]==key and p[1]==(ver[min(a,b)],ver[max(a,b)],ver[t]):
            top=stack[0] if stack else '-'
            cnt_any[top]+=1
            if p[2]: cnt[top]+=1
            pending.pop(t)
            ver[t]+=1; fresh[t]=False
            continue
        wasf=fresh.get(t,False)
        ver[t]+=1; fresh[t]=False
        pending[t]=(key,(ver[min(a,b)],ver[max(a,b)],ver[t]),wasf)
        continue
    # generic: writes
    if op in ('CX','X','NEG','CCX'):
        w=qs[-1:]
    elif op in ('SWAP','CSWAP'):
        w=qs[-2:]
    elif op=='HMR':
        w=qs[:1]
    else: w=[]
    for q in w: ver[q]+=1; fresh[q]=False
print('fresh-target recompute pairs by stage', dict(cnt), sum(cnt.values()))
print('any recompute pairs', dict(cnt_any), sum(cnt_any.values()))
