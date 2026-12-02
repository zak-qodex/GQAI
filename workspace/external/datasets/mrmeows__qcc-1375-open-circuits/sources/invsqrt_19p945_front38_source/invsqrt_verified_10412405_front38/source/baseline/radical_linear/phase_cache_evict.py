#!/usr/bin/env python3
"""Evict the old one-product high-phase cache for one extra Toffoli.

The product is used for two rotations, with several other reads between.
Recomputing its second use removes one live workspace through those reads.
Both controls remain unchanged, and each read's own HMR phase repair stays.
"""
from pathlib import Path
import argparse,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_linear'),str(ROOT/'official/kickmix')]
import parked_input_allocator as P
QRE=re.compile(r'\bq(\d+)\b')
def qs(l):return list(map(int,QRE.findall(l)))

def transform(lines):
    begin=next(i for i,l in enumerate(lines) if l.startswith('Z_POW '))
    end=next(i for i in range(begin,len(lines)) if lines[i].startswith('HMR ') and lines[i].split()[2]=='b8')
    found=[]
    for i in range(begin,end-1):
        if not lines[i].startswith('CCX ') or not lines[i+1].startswith('CX '):continue
        a,b,t=qs(lines[i]);src,read=qs(lines[i+1])
        if src!=t or read==t:continue
        erase=next((j for j in range(i+2,end) if lines[j].startswith(f'HMR q{t} ')),None)
        if erase is None or erase+1>=end:continue
        bit=lines[erase].split()[2]
        if lines[erase+1]!=f'CZ q{a} q{b} if {bit}':continue
        uses=[j for j in range(i+2,erase) if t in qs(lines[j])]
        if len(uses)!=1 or lines[uses[0]]!=f'CX q{t} q{read}':continue
        second=uses[0]
        if second!=erase-1:continue
        written=set()
        for l in lines[i+2:second]:
            op=l.split()[0];v=qs(l)
            if op in ('X','CX','CCX','R','HMR'):written.add(v[-1])
            elif op in ('SWAP','CSWAP'):written.update(v[-2:])
        if written&{a,b}:continue
        found.append((i,second,erase,a,b,t,read))
    assert len(found)==1,found
    first,second,erase,a,b,t,read=found[0]
    out=[]
    for i,l in enumerate(lines):
        if i==first:out.append(f'CCX q{a} q{b} q{read}')
        elif i==second:out.append(f'CCX q{a} q{b} q{read}')
        elif i not in (first+1,erase,erase+1):out.append(l)
    return out,dict(first=first,second=second,erasure=erase,controls=[a,b],cache=t,
                    read=read,extra_toffolis=1,certificate='Controls never written between uses; original read repairs retained.')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
    out,meta=transform(a.input.read_text().splitlines());a.output.write_text('\n'.join(out)+'\n')
    a.output.with_suffix('.evict.json').write_text(json.dumps(meta,indent=2))
    colored,allocation=P.recolor(out);a.output.with_name(a.output.stem+'_allocated.kmx').write_text('\n'.join(colored)+'\n')
    import kickmix as km
    c=km.Circuit('\n'.join(colored)+'\n');c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    print(meta,'Q',allocation['Q'],'staticT',c.operation_statistics().num_toffoli_like,flush=True)
