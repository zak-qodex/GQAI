"""Borrow an affine-redundant live lookup output as a clean parent helper.

The output frame P=k+sum(p_i q_i)=0 is chosen orthogonal to both
multi-target update vectors U,V.  Its pivot therefore stays zero in the
encoded frame under F*U+F*c*V, and can hold F until its existing HMR.
No new measurements or Toffolis are introduced.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'radical_phase')]
import borrow_allocator as B
from address_probe import states_at,N
FULL=(1<<N)-1

def parity(items):
    out=set()
    for x in items:out.symmetric_difference_update({x})
    return out

def blocks(lines):
    found=[]
    for start,l in enumerate(lines):
        if not l.startswith('R ') or start+1>=len(lines):continue
        t=B.qs(l)[0]
        p=lines[start+1].split()
        if p[0]!='CCX' or 'if' in p or B.qs(lines[start+1])[-1]!=t:continue
        a,b,_=B.qs(lines[start+1]);j=start+2;u=[]
        while j<len(lines) and lines[j].startswith(f'CX q{t} ') and ' if 'not in lines[j]:
            u.append(B.qs(lines[j])[1]);j+=1
        if not u or j>=len(lines) or not lines[j].startswith('CX '):continue
        v=B.qs(lines[j])[0];fan=[]
        while j<len(lines) and lines[j].startswith(f'CX q{v} ') and ' if 'not in lines[j]:
            fan.append(lines[j]);j+=1
        if not fan or j+1>=len(lines) or not lines[j].startswith('CCX '):continue
        controls=B.qs(lines[j]);
        if len(controls)!=3 or controls[0]!=t or controls[2]!=v:continue
        c=controls[1]
        if not lines[j+1].startswith(f'HMR q{t} '):continue
        bit=lines[j+1].split()[2];end=j+2+len(fan)
        if lines[j+2:end]!=fan or end>=len(lines):continue
        if lines[end]!=f'CZ q{a} q{b} if {bit}':continue
        if len({a,b,c,t,v})!=5:continue
        U=parity(u);V=parity([v]+[B.qs(x)[1]for x in fan])
        if {a,b,c,t}&(U|V):continue
        found.append(dict(start=start,stop=end+1,temporary=t,controls=[a,b,c],child_pivot=v,U=sorted(U),V=sorted(V),bit=bit))
    return found

def relation(state,block,active):
    banned={block['temporary'],block['child_pivot'],*block['controls']}
    variables=sorted((active|set(block['U'])|set(block['V']))-banned)
    # Adjoin formal U,V coordinates to find relations invariant under both.
    columns=[FULL]+[state[q]|(int(q in block['U'])<<N)|(int(q in block['V'])<<(N+1))for q in variables]
    basis={};kernels=[]
    for i,value in enumerate(columns):
        mask=1<<i
        while value:
            p=value.bit_length()-1
            if p not in basis:basis[p]=(value,mask);break
            v,m=basis[p];value^=v;mask^=m
        if not value and mask>>1:kernels.append(mask)
    candidates=[]
    for mask in kernels:
        terms=[q for i,q in enumerate(variables,1)if mask>>i&1]
        for pivot in terms:
            # Prefer an already live output, then a short affine relation.
            candidates.append((len(terms),int(pivot not in active),pivot,bool(mask&1),[q for q in terms if q!=pivot]))
    if not candidates:return None,dict(affine_invariant_nullity=len(kernels),variables=variables)
    _,_,pivot,const,rest=min(candidates)
    value=FULL if const else 0
    for q in [pivot]+rest:value^=state[q]
    assert not value
    assert sum(q in block['U'] for q in [pivot]+rest)%2==0
    assert sum(q in block['V'] for q in [pivot]+rest)%2==0
    return dict(pivot=pivot,constant=const,other_wires=rest),dict(affine_invariant_nullity=len(kernels),variables=variables)

def simulate(state,lines):
    q=state[:];hmr=[]
    for l in lines:
        p=l.split();op=p[0];v=B.qs(l)
        if op=='X':q[v[0]]^=FULL
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
        elif op=='R':assert q[v[0]]==0,l
        elif op=='HMR':hmr.append((p[2],q[v[0]]));q[v[0]]=0
        elif op=='CZ':pass
        else:raise AssertionError(l)
    return q,hmr

def transform(lines,only_peaks=True):
    counts=B.live_count(lines);candidates=blocks(lines);out=[];records=[];prev=0
    active=set(range(22));active_before=[]
    for l in lines:
        active_before.append(active.copy())
        if not l.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')):active.update(B.qs(l))
        if l.startswith('HMR '):active.remove(B.qs(l)[0])
    for b in candidates:
        s,e=b['start'],b['stop']
        if only_peaks and max(counts[s:e])<=66:continue
        state=states_at(lines,s)
        rel,meta=relation(state,b,active_before[s])
        if rel is None:
            records.append(dict(**b,**meta,status='NO_AFFINE_INVARIANT'))
            print('QROM_NO_RELATION',s,meta['affine_invariant_nullity'],flush=True)
            continue
        p,t=rel['pivot'],b['temporary']
        encode=([f'X q{p}']if rel['constant']else[])+[f'CX q{q} q{p}'for q in rel['other_wires']]
        middle=[]
        for l in lines[s+1:e]:
            v=B.qs(l)
            if l.startswith('CX ') and v[-1]==p:continue
            middle.append(B.QRE.sub(lambda m:'q'+str(p)if int(m[1])==t else m[0],l))
        new=encode+middle+encode[::-1]
        oldstate,oldm=simulate(state,lines[s:e]);newstate,newm=simulate(state,new)
        assert oldstate==newstate,(s,p)
        assert oldm==newm,(s,'HMR function changed')
        out+=lines[prev:s]+new;prev=e
        records.append(dict(**b,**meta,frame=rel,status='PASS',all_domain_inputs=N,
                            complete_basis_equal=True,hmr_functions_equal=True,
                            unchanged_toffolis=True,new=new))
        print('QROM_BORROW',s,'pivot',p,'frame',rel,'peak',max(counts[s:e]),flush=True)
    out+=lines[prev:]
    return out,dict(rewrites=sum(r['status']=='PASS'for r in records),records=records,
                   source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
                   exact_identity='P=0 and P.U=P.V=0; encode P into its pivot, use it for F, retain the original HMR/CZ, then decode the invariant output frame.')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    p=Path(a.input);raw=gzip.decompress(p.read_bytes()).decode()if p.suffix=='.gz'else p.read_text()
    out,proof=transform(raw.splitlines());raw='\n'.join(out)+'\n';p=Path(a.output);p.write_bytes(gzip.compress(raw.encode(),mtime=0))
    proof['peak_live']=max(B.live_count(out));proof['output_sha256']=hashlib.sha256(raw.encode()).hexdigest()
    p.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print('RESULT',proof['rewrites'],proof['peak_live'],flush=True)
