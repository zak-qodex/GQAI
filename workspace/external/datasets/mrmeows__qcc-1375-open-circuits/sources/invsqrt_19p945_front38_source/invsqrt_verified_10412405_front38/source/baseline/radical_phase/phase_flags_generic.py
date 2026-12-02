"""The certified phase-flag recycling identity after physical recoloring."""
from pathlib import Path
import re,json,argparse
QRE=re.compile(r'\bq(\d+)\b')
def qs(line):return list(map(int,QRE.findall(line)))

def restore_native_inverse(L,copy,ext,undo2,undo1):
    """Undo one affine CSWAP erasure whose repair prematurely needs flag1."""
    for s in range(undo2,undo1-9):
        if not L[s].startswith('CX ') or qs(L[s])[1]!=copy:continue
        a=qs(L[s])[0]
        if not L[s+1].startswith(f'HMR q{a} '):continue
        bit=L[s+1].split()[2]
        if L[s+2:s+6]!=[f'CZ q42 q{copy} if {bit}',f'Z q41 if {bit}',f'Z q{copy} if {bit}',f'Z q{ext} if {bit}']:continue
        if not L[s+6].startswith('CX q41 '):continue
        dest=qs(L[s+6])[1]
        if L[s+7:s+10]!=[f'CX q{copy} q{dest}',f'CX q{ext} q{dest}',f'CX q{dest} q{copy}']:continue
        e=s+10
        dest_end=next(i for i in range(e,len(L)) if L[i].startswith(f'HMR q{dest} '))
        a_next=next(i for i in range(e,len(L)) if a in qs(L[i]))
        a_end=next(i for i in range(a_next,len(L)) if L[i].startswith(f'HMR q{a} '))
        fresh=1+max(map(int,QRE.findall('\n'.join(L))));out=[]
        for i,l in enumerate(L):
            if i==s:out.append(f'CSWAP q42 q{a} q{copy}')
            if s<=i<e:continue
            mapping={}
            if e<=i<=dest_end:mapping[dest]=a
            if a_next<=i<=a_end:mapping[a]=fresh
            out.append(QRE.sub(lambda m:'q'+str(mapping.get(int(m[1]),int(m[1]))),l))
        return out,{'start':s,'old_carrier':a,'new_carrier':dest,'renamed_next_lifetime':[a,fresh,a_next,a_end]}
    return L,None

def transform(L,both=True):
    first_rotation=next(i for i,l in enumerate(L) if l.startswith('Z_POW '))
    end2=max(i for i in range(first_rotation) if L[i].startswith('CSWAP q42 '))
    end1=max(i for i in range(end2) if L[i].startswith('CSWAP q41 '))
    swaps=[];j=end1
    while L[j].startswith('CSWAP q41 '):swaps.append(qs(L[j])[1:]);j-=1
    assert len(swaps)==7
    word=[swaps[0][0]]+[p[1] for p in swaps[:-1]]
    high=swaps[-1][1]
    ands=[qs(L[i]) for i in range(end1+1,end2) if L[i].startswith('CCX q42 ')]
    assert len(ands)==2,ands
    copy=ands[0][1];ext=[a[2] for a in ands]
    assert ands[1][1]==high
    start=max(i for i in range(end1) if L[i]==f'CX q41 q{copy}')
    undo2=next(i for i in range(end2+1,len(L)) if L[i]==L[end2])
    undo1=next(i for i in range(undo2+1,len(L)) if L[i]==L[end1])
    L,native=restore_native_inverse(L,copy,ext[0],undo2,undo1)
    if native:
        undo2=next(i for i in range(end2+1,len(L)) if L[i]==L[end2])
        undo1=next(i for i in range(undo2+1,len(L)) if L[i]==L[end1])
    n=1+max(map(int,QRE.findall('\n'.join(L))));full=(1<<512)-1;q=[0]*n
    for a,w in enumerate(word):q[w]=sum(((x>>a)&1)<<x for x in range(512))
    q[high]=full
    for a,w in enumerate([41,42]):q[w]=sum(((x>>(7+a))&1)<<x for x in range(512))
    for i in range(start,end2+1):
        l=L[i];op=l.split()[0];v=qs(l)
        if op=='R':assert not q[v[0]]
        elif op=='X':q[v[0]]^=full
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
        elif op=='CSWAP':
            c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z
        else:raise ValueError(l)
        if i==end1:assert q[41]==q[copy]
    assert q[42]==q[ext[0]]|q[ext[1]]
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
    restore1=undo1
    assert not any(41 in qs(l) for l in L[end2+1:restore1])
    before={restore1:[f'CX q{copy} q41']}
    after={end1:[f'HMR q41 b{bit}',f'Z q{copy} if b{bit}']}
    if both:
        a,b=ext
        after[end2]=[f'HMR q42 b{bit+1}',f'Z q{a} if b{bit+1}',f'Z q{b} if b{bit+1}',f'CZ q{a} q{b} if b{bit+1}']
        before[undo2]=[f'CX q{a} q42',f'CX q{b} q42',f'CCX q{a} q{b} q42']
    out=[]
    for i,l in enumerate(L):out+=before.get(i,[])+[l]+after.get(i,[])
    return out,{'cases':512,'start':start,'end1':end1,'end2':end2,'undo2':undo2,'undo1':undo1,
                'restore1':restore1,'word':word,'constant_high':high,'copy':copy,'extensions':ext,
                'native_inverse':native,'extra_toffolis':int(both)+int(native is not None)}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
    L,r=transform(a.input.read_text().splitlines());a.output.write_text('\n'.join(L)+'\n');a.output.with_suffix('.flags.json').write_text(json.dumps(r,indent=2));print(r)
