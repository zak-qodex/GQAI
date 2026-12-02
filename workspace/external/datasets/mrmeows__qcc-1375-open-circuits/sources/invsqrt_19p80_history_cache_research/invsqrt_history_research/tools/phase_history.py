"""Cache affine histories for Pauli phase and arithmetic gates at fixed width.
A sampled search proposes identities; full-domain replay independently certifies
all selected identities and their phase-only measurement cleanup.
"""
from pathlib import Path
import argparse,sys,os,re,json,time,hashlib,itertools,heapq
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
DEFAULT=ROOT/'baseline'

def add(basis,v,c):
    while v:
        p=v.bit_length()-1
        if p in basis:v^=basis[p][0];c^=basis[p][1]
        else:basis[p]=(v,c);return

def solve(basis,v):
    c=0
    while v:
        p=v.bit_length()-1
        if p not in basis:return None
        v^=basis[p][0];c^=basis[p][1]
    return c

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--base',type=Path,default=DEFAULT);ap.add_argument('--input',type=Path);ap.add_argument('--output',type=Path,default=ROOT/'new/phase_history');ap.add_argument('--all-gates',action='store_true');ap.add_argument('--cap',type=int,default=63);ap.add_argument('--greedy',action='store_true');a=ap.parse_args()
    release=a.base.resolve();base=release/'source/baseline';os.chdir(base)
    sys.path[:0]=[str(base/'round7_arithmetic'),str(base/'radical_norm'),str(base/'official/kickmix'),str(release/'compiler')]
    import address_inplace_physical as I
    from exact_phase_ledger import simulate
    P=I.P;B=I.B;src=(a.input or release/'invsqrt.kmx').resolve();L=src.read_text().splitlines()
    # The sequential normalization suffix has conditional liveness and is kept byte-identical.
    cut=41437
    if src.name!='invsqrt.kmx' or src.parent!=release:
        # Caller supplies cut in a sidecar or use unchanged byte-identical suffix anchor.
        tail=(release/'invsqrt.kmx').read_text().splitlines()[41437:]
        assert L[-len(tail):]==tail;cut=len(L)-len(tail)
    rng=np.random.default_rng(908271);xs=np.unique(np.r_[np.arange(1,513,dtype=np.uint32),rng.integers(1,P.N+1,4096,dtype=np.uint32)])
    full=(1<<len(xs))-1;q=I.initial(L,xs);active=set(range(22));stack=[];basis=None;records=[];wires=[];events=[];start=0;probes=0
    def begin(ix):
        nonlocal basis,wires,events,start
        start=ix;wires=sorted(active);events=[];basis={};add(basis,full,1)
        for j,w in enumerate(wires):add(basis,q[w],1<<(j+1))
    for ix,line in enumerate(L[:cut]):
        p=line.split();op=p[0];w=B.qs(line)
        if op=='PUSH_CONDITION':stack.append(q[:]);basis=None;continue
        if op=='POP_CONDITION':assert stack.pop()==q;basis=None;continue
        newactive=active|set(w) if op not in ('REGISTER','APPEND_TO_REGISTER','INFO_TAG') else active
        if len(newactive)>a.cap-1:basis=None
        elif basis is None:begin(ix)
        proposals=[]
        if op=='CCZ':
            for aa,bb,tt in [(w[0],w[1],w[2]),(w[0],w[2],w[1]),(w[1],w[2],w[0])]:proposals.append((q[aa]&q[bb],[aa,bb],[tt]))
        elif a.all_gates and op=='CCX':proposals=[(q[w[0]]&q[w[1]],w[:2],[w[2]])]
        elif a.all_gates and op=='CSWAP':proposals=[(q[w[0]]&(q[w[1]]^q[w[2]]),w,[w[1],w[2]])]
        if basis is not None and proposals:
            probes+=1
            for value,ctrl,targets in proposals:
                enc=solve(basis,value)
                if enc is not None:
                    records.append(dict(start=start,stop=ix+1,gate=ix,op=op,controls=ctrl,targets=targets,terms=[j for j in range(enc.bit_length())if enc>>j&1],wires=wires[:],events=events[:],depth=len(stack),extra_if=' if ' in line,expected_saving=2**(-len(stack)-int(' if 'in line))))
                    print('PROPOSAL',ix,op,'start',start,'events',len(events),'depth',len(stack),flush=True)
                    if a.greedy:basis=None
                    break
        before=q[:];I.small_step(q,line,full,[])
        active=newactive
        if op=='HMR':active.remove(w[0])
        if basis is not None and op in ('CCX','CSWAP','HMR'):
            target=w[-1] if op=='CCX' else w[1] if op=='CSWAP' else w[0]
            value=before[target]^q[target]
            if value:
                events.append(dict(line=ix,wire=target,measurement=op=='HMR'))
                add(basis,value,1<<(len(wires)+len(events)))
    # Disjoint windows, maximize expected saving / interval length.
    chosen=[];occupied=set()
    for r in sorted(records,key=lambda r:(-r['expected_saving'],r['stop']-r['start'],r['gate'])):
        if any(i in occupied for i in range(r['start'],r['stop'])):continue
        chosen.append(r);occupied.update(range(r['start'],r['stop']))
    chosen.sort(key=lambda r:r['start']);print('SELECTED',len(chosen),sum(r['expected_saving']for r in chosen),flush=True)
    q=I.initial(L,np.arange(1,P.N+1,dtype=np.uint32));at=0;replacements={};proofs=[]
    fresh=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))));started=time.monotonic()
    for serial,r in enumerate(chosen):
        while at<r['start']:P.basis_step(q,L[at]);at+=1
        entry=q+[0];cache=63;bit=fresh+serial;terms=set(r['terms']);body=[f'R q{cache}']
        if 0 in terms:body.append(f'X q{cache}')
        for j,w in enumerate(r['wires'],1):
            if j in terms:body.append(f'CX q{w} q{cache}')
        watches={e['line']:e for j,e in enumerate(r['events'],len(r['wires'])+1)if j in terms}
        for ix in range(r['start'],r['stop']):
            line=L[ix]
            if ix in watches:body.append(f'CX q{watches[ix]["wire"]} q{cache}')
            if ix==r['gate']:
                suffix=' if '+line.split(' if ')[1] if ' if 'in line else ''
                if r['op']=='CCZ':body.append(f'CZ q{cache} q{r["targets"][0]}'+suffix)
                else:
                    for w in r['targets']:body.append(f'CX q{cache} q{w}'+suffix)
                body.append(f'HMR q{cache} b{bit}')
                if r['op']!='CSWAP':body.append('CZ '+' '.join(f'q{w}'for w in r['controls'])+f' if b{bit}')
                else:
                    for w in r['controls'][1:]:body.append(f'CZ q{r["controls"][0]} q{w} if b{bit}')
            else:body.append(line)
            if ix in watches and not watches[ix]['measurement']:body.append(f'CX q{watches[ix]["wire"]} q{cache}')
        # Controls at the replaced gate must still describe the cached function.
        st=entry[:]
        for line in body:
            if line.startswith('HMR q63'):
                v=P.MASK
                if r['op']=='CSWAP':v=st[r['controls'][0]]&(st[r['controls'][1]]^st[r['controls'][2]])
                else:
                    for w in r['controls']:v&=st[w]
                assert st[63]==v,('cache identity',r['gate'])
            P.basis_step(st,line)
        oldend,oldphase=simulate(entry,L[r['start']:r['stop']]);newend,newphase=simulate(entry,body)
        assert oldend==newend and oldphase==newphase,('endpoint/phase',r['gate'])
        replacements[r['start']]=(r['stop'],body);proofs.append(dict(**r,full_legal_inputs=P.N,phase_identity=True))
    prefix=[];ix=0
    while ix<cut:
        if ix in replacements:ix,body=replacements[ix];prefix+=body
        else:prefix.append(L[ix]);ix+=1
    # Interval-color only the prefix and restore ALL physical boundary ports.
    intervals=[];opened={i:0 for i in range(22)}
    for ix,l in enumerate(prefix):
        if l.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')):continue
        for w in B.qs(l):opened.setdefault(w,ix)
        if l.startswith('HMR '):w=B.qs(l)[0];intervals.append((opened.pop(w),ix,w))
    intervals +=[(s,len(prefix),w)for w,s in opened.items()];starts={};ends={}
    for s,e,w in intervals:starts.setdefault(s,[]).append(w);ends.setdefault(e,[]).append(w)
    mapping={};free=[];n=0;out=[]
    for ix,l in enumerate(prefix):
        for w in sorted(starts.get(ix,[])):
            if free:p=heapq.heappop(free)
            else:p=n;n+=1
            mapping[w]=p
        out.append(l if l.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')) else B.QRE.sub(lambda m:'q'+str(mapping[int(m[1])]),l))
        for w in ends.get(ix,[]):heapq.heappush(free,mapping.pop(w))
    assert n<=a.cap,n
    for w in sorted(mapping):
        p=mapping[w]
        if w==p:continue
        out.append(f'SWAP q{p} q{w}')
        for v,pv in list(mapping.items()):
            if pv==p:mapping[v]=w
            elif pv==w:mapping[v]=p
    assert all(w==p for w,p in mapping.items());out+=L[cut:]
    text='\n'.join(out)+'\n';a.output.parent.mkdir(parents=True,exist_ok=True);a.output.with_suffix('.kmx').write_text(text)
    c=I.km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb');st=c.operation_statistics()
    report=dict(status='EXACT_FULL_DOMAIN_HISTORY_PHASE_PASS',probes=probes,proposed=len(records),accepted=len(chosen),Q=c.num_qubits,static_toffolis=st.num_toffoli_like,fine=st.num_z_pow(min_clifford_hierarchy_level=4),mean_saving=sum(r['expected_saving']for r in chosen),source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),records=proofs,proof_seconds=time.monotonic()-started)
    a.output.with_suffix('.json').write_text(json.dumps(report,indent=2));print('DONE',json.dumps({k:v for k,v in report.items()if k!='records'}),flush=True)
if __name__=='__main__':main()
