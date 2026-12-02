#!/usr/bin/env python3
"""Exact legal-domain Boolean simplification, with certified affine erasure.
Every chosen identity is checked on the bitset of all 3,133,452 legal inputs.
"""
from pathlib import Path
import argparse, re, json, time
import numpy as np

P=argparse.ArgumentParser()
P.add_argument('input'); P.add_argument('output')
P.add_argument('--no-affine', action='store_true')
P.add_argument('--decompose-swaps', action='store_true')
P.add_argument('--max-x',type=int,default=3133452)
P.add_argument('--simplify-zero',action='store_true')
P.add_argument('--keep-carry-resets',action='store_true',help='With --simplify-zero, preserve R immediately before a surviving CCX on the same target.')
a=P.parse_args()
lines=Path(a.input).read_text().splitlines()
maxq=max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))))
newb=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
N=a.max_x; mask=(1<<N)-1
xs=np.arange(1,N+1,dtype=np.uint32)
q=[0]*(maxq+1)
for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
rx=np.random.default_rng(7261).integers(1,N+1,size=512,dtype=np.uint32)
smask=(1<<len(rx))-1
sq=[0]*(maxq+1)
for i in range(22):sq[i]=int.from_bytes(np.packbits(((rx>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
initial=list(q); initialsq=list(sq)
stack=[]; out=[]; changes=[]; zero_hmr_ids=set(); t0=time.time(); nn=0

# Candidate affine combinations are located using 512 sample inputs then certified
# by checking equality of the packed function values over the entire legal domain.
def affine(v, sv, exclude):
    if not v:return (0,0)
    if v==mask:return (1,0)
    for i,(qq,ss) in enumerate(zip(q,sq)):
        if i==exclude:continue
        if ss==sv and qq==v:return (0,1<<i)
        if ss==(sv^smask) and qq==(v^mask):return (1,1<<i)
    if a.no_affine:return None
    basis={}
    # Constant is encoded by bit maxq+1 of the combination mask.
    for i,ss in [(maxq+1,smask)]+[(i,s) for i,s in enumerate(sq) if i!=exclude]:
        comb=1<<i
        while ss:
            k=ss.bit_length()-1
            if k in basis:
                b,c=basis[k];ss^=b;comb^=c
            else:
                basis[k]=(ss,comb);break
    s=sv; comb=0
    while s:
        k=s.bit_length()-1
        if k not in basis:return None
        b,c=basis[k]; s^=b; comb^=c
    value=mask if (comb>>(maxq+1))&1 else 0
    for i in range(maxq+1):
        if comb>>i&1:value^=q[i]
    if value!=v:return None
    return ((comb>>(maxq+1))&1,comb&((1<<(maxq+1))-1))

def terms(result):
    c,m=result;return c,[i for i in range(maxq+1) if m>>i&1]

def handle(line,idx):
    global nn
    p=line.split(); op=p[0] if p else ''
    qs=list(map(int,re.findall(r'\bq(\d+)\b',line)))
    if op=='PUSH_CONDITION':
        stack.append((list(q),list(sq),idx));out.append(line);return
    if op=='POP_CONDITION':
        old,olds,entry=stack.pop()
        changed=[i for i,(v,w) in enumerate(zip(old,q)) if v!=w]
        if changed:raise RuntimeError(f'Condition block {entry}..{idx} changes basis {changed}; cannot certify all random branches')
        if olds!=sq:raise RuntimeError('signature mismatch')
        out.append(line);return
    if ' if ' in line and op not in ['Z','CZ','CCZ','Z_POW','BIT_INVERT']:
        raise RuntimeError(f'Unexpected conditional basis operation {idx}: {line}')
    if a.simplify_zero and not a.keep_carry_resets and op=='R' and q[qs[0]]==0:return
    if a.simplify_zero and op=='CX' and q[qs[0]]==0:return
    if a.simplify_zero and op in ['Z','Z_POW'] and q[qs[0]]==0:return
    if a.simplify_zero and op=='CZ' and (q[qs[0]]&q[qs[1]])==0:return
    if op in ['R','HMR']:
        if a.simplify_zero and op=='HMR' and not q[qs[0]]:zero_hmr_ids.add(id(line))
        if op=='R' and q[qs[0]]:raise RuntimeError(f'Nonclean R {idx}: {line}')
        q[qs[0]]=sq[qs[0]]=0
    elif op=='X':
        t=qs[0];q[t]^=mask;sq[t]^=smask
    elif op=='CX':
        c,t=qs;q[t]^=q[c];sq[t]^=sq[c]
    elif op=='SWAP':
        c,t=qs;q[c],q[t]=q[t],q[c];sq[c],sq[t]=sq[t],sq[c]
    elif op=='CSWAP':
        c,s,t=qs
        if a.decompose_swaps:
            opos,cpos=len(out),len(changes)
            handle(f'CX q{s} q{t}',idx)
            handle(f'CCX q{c} q{t} q{s}',idx)
            handle(f'CX q{s} q{t}',idx)
            if len(changes)==cpos:out[opos:]=[line]
            return
        d=(q[s]^q[t])&q[c];sd=(sq[s]^sq[t])&sq[c]
        if d==0:
            changes.append({'line':idx,'old':line,'new':[],'kind':'empty_cswap','conditional_depth':len(stack)})
            return
        if d==(q[s]^q[t]):
            out.append(f'SWAP q{s} q{t}')
            changes.append({'line':idx,'old':line,'new':out[-1:],'kind':'unconditional_swap','conditional_depth':len(stack)})
        else:out.append(line)
        q[s]^=d;q[t]^=d;sq[s]^=sd;sq[t]^=sd
        return
    elif op=='CCX':
        c,d,t=qs;f=q[c]&q[d];sf=sq[c]&sq[d];v=q[t]^f;sv=sq[t]^sf
        nn+=1; replacement=None;kind=None
        if f==0:replacement=[];kind='zero_product'
        elif f==mask:replacement=[f'X q{t}'];kind='constant_product'
        else:
            # A linear product can directly replace the nonlinear gate.
            af=affine(f,sf,t)
            if af is not None:
                k,inds=terms(af);replacement=([f'X q{t}'] if k else [])+[f'CX q{i} q{t}' for i in inds];kind='affine_product'
            else:
                av=affine(v,sv,t)
                if av is not None:
                    k,inds=terms(av)
                    replacement=[f'HMR q{t} b{newb}',f'CZ q{c} q{d} if b{newb}']
                    replacement += [f'Z q{i} if b{newb}' for i in inds]
                    if k:replacement += [f'X q{t}',f'Z q{t} if b{newb}']
                    replacement += [f'CX q{i} q{t}' for i in inds]
                    kind='affine_output_erasure'
        if replacement is not None:
            out.extend(replacement);changes.append({'line':idx,'old':line,'new':replacement,'kind':kind,'conditional_depth':len(stack)})
        else:out.append(line)
        q[t]=v;sq[t]=sv
        if nn%200==0:print('progress',idx,'CCX',nn,'savings',len(changes),'seconds',round(time.time()-t0,2),flush=True)
        return
    out.append(line)

for idx,line in enumerate(lines,1):handle(line,idx)
assert not stack
assert q==initial, [i for i,(v,w) in enumerate(zip(q,initial)) if v!=w]
assert sq==initialsq
# A zero-target HMR has no quantum backaction. Remove it only when its
# random classical result is overwritten before any remaining read.
dead=[]
for oi,ol in enumerate(out):
    if id(ol) not in zero_hmr_ids:continue
    bit=ol.split()[2];unused=True
    for later in out[oi+1:]:
        pp=later.split()
        if bit not in pp:continue
        unused=(pp[0]=='HMR' and pp[2]==bit) or (pp[0] in ['BIT_STORE0','BIT_STORE1'] and pp[1]==bit)
        break
    if unused:dead.append(oi)
if dead:
    dd=set(dead);out=[line for i,line in enumerate(out) if i not in dd]
    print('removed dead zero-HMR',len(dead),flush=True)
if a.simplify_zero and a.keep_carry_resets:
    kept=[];removed_resets=0;kept_resets=0
    for i,line in enumerate(out):
        pp=line.split()
        if pp[0]=='R':
            nn=out[i+1].split() if i+1<len(out) else []
            # Every surviving source CCX passed the exhaustive nonzero test.
            # This exact adjacency preserves Gidney carry-recognition patterns.
            if not(len(nn)==4 and nn[0]=='CCX' and nn[-1]==pp[1]):
                removed_resets+=1;continue
            kept_resets+=1
        kept.append(line)
    out=kept
    print('carry resets retained',kept_resets,'other zero resets removed',removed_resets,flush=True)
Path(a.output).write_text('\n'.join(out)+'\n')
Path(a.output+'.changes.json').write_text(json.dumps(changes,indent=2)+'\n')
from collections import Counter
print('DONE',len(lines),'->',len(out),'changes',len(changes),Counter(x['kind'] for x in changes),'seconds',time.time()-t0,flush=True)
try:
 import kickmix as km
 c=km.Circuit.from_file(a.output)
 c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb')
 print('Q',c.num_qubits,'stats',c.operation_statistics(),flush=True)
except ImportError:pass
