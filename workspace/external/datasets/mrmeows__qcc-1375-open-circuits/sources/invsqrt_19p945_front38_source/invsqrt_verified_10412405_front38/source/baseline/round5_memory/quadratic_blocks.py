"""Synthesize complete leaf conditional phase repairs using only Clifford phases.

Each accepted block restores its basis, restores any externally visible
classical parity frame, and cancels every local HMR outcome's phase. Its
remaining phase functions are independently fit to quadratics of entry-live
wires and checked across all3,133,452 legal inputs. Removing its local
random outcomes is permitted only if they are overwritten before later use.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys,time
from collections import defaultdict
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['round5_memory','radical_norm','official/kickmix']]
import quadratic_phase as Q
import borrow_allocator as B
import kickmix as km
N=Q.N;FULL=(1<<N)-1
BRE=re.compile(r'\bb(\d+)\b')

def advance(q,line):
    op=line.split()[0];v=B.qs(line)
    if op in ['R','HMR']:
        if op=='R':assert not q[v[0]]
        q[v[0]]=0
    elif op=='X':q[v[0]]^=FULL
    elif op=='CX':q[v[1]]^=q[v[0]]
    elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
    elif op=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]]
    elif op=='CSWAP':
        d=q[v[0]]&(q[v[1]]^q[v[2]]);q[v[1]]^=d;q[v[2]]^=d

def evaluate(q0,active,block,parent,offset):
    q=q0.copy();a=set(active);bits={parent:{('one',)}};phase=defaultdict(int);written=set();local=set();erases={}
    get=lambda b:bits.setdefault(b,{('b',b)})
    for j,l in enumerate(block):
        op=l.split()[0];w=B.qs(l);bb=list(map(int,BRE.findall(l)));a.update(w)
        if op=='HMR':
            b=bb[0];symbol=('m',offset+j);phase[symbol]^=q[w[0]];bits[b]={symbol};local.add(symbol);written.add(b);erases[w[0]]=b
        elif op=='BIT_INVERT':
            get(bb[0]).symmetric_difference_update(get(bb[1]) if len(bb)>1 else {('one',)});written.add(bb[0])
        elif op in ['Z','CZ','CCZ','NEG']:
            value=FULL
            for wire in w:value&=q[wire]
            for symbol in get(bb[0]) if bb else {('one',)}:phase[symbol]^=value
        elif op not in ['R','X','CX','CCX','SWAP','CSWAP']:return None,'unsupported '+op
        advance(q,l)
        if op=='HMR':a.remove(w[0])
    if q!=q0:return None,'basis changed'
    if parent in written:return None,'parent written'
    if any(phase[m]for m in local):return None,'local random phase remains'
    for b in written:
        if not(bits.get(b,set())&local) and bits[b]!={('b',b)}:return None,'external classical frame changed'
    visible={b for b in written if bits.get(b,set())&local}
    return dict(phase={s:v for s,v in phase.items()if v and s not in local},visible=visible,
                released=sorted(set(active)-a),erases=erases,local_measurements=len(local)),None

def later_unused(lines,start,bit):
    for l in lines[start:]:
        pp=l.split()
        if f'b{bit}' not in pp:continue
        return (pp[0]=='HMR' and pp[2]==f'b{bit}') or(pp[0] in ['BIT_STORE0','BIT_STORE1']and pp[1]==f'b{bit}')
    return True

def transform(lines):
    stack=[];leaves={}
    for i,l in enumerate(lines):
        if l.startswith('PUSH_CONDITION'):
            if stack:stack[-1][1]=True
            stack.append([i,False])
        elif l=='POP_CONDITION':
            a,haschild=stack.pop()
            if not haschild and any(s.startswith(('CCX ','CCZ ','CSWAP '))for s in lines[a+1:i]):leaves[a]=i
    maxq=max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))));xs=np.arange(1,N+1,dtype=np.uint32);q=[0]*(maxq+1)
    for j in range(22):q[j]=int.from_bytes(np.packbits(((xs>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
    initial=q.copy();active=set(range(22));stack=[];out=[];records=[];i=0;t0=time.time()
    sample=np.unique(np.r_[np.arange(4096),np.random.default_rng(20261028).integers(0,N,size=4096)])
    while i<len(lines):
        l=lines[i];op=l.split()[0];w=B.qs(l)
        if i in leaves:
            end=leaves[i];parent=int(BRE.findall(l)[0]);block=lines[i+1:end]
            rec=dict(start=i,end=end,condition=parent,old_toffolis=sum(s.startswith(('CCX ','CCZ ','CSWAP '))for s in block))
            info,reason=evaluate(q,active,block,parent,i+1)
            if info is not None and any(not later_unused(lines,end+1,b)for b in info['visible']):reason='local outcome later used';info=None
            replacement=[];proof=[]
            if info is not None:
                for symbol,target in info['phase'].items():
                    terms,cert=Q.solve_value(q,active,target,[],sample);proof.append(dict(symbol=list(symbol),**cert))
                    if terms is None:reason='phase outside quadratic span';break
                    suffix=''if symbol==('one',)else f' if b{symbol[1]}'
                    for term in terms:replacement.append(('NEG'if not term else f'Z q{term[0]}'if len(term)==1 else f'CZ q{term[0]} q{term[1]}')+suffix)
                else:
                    for wire in info['released']:
                        assert not q[wire]
                        replacement.append(f'HMR q{wire} b{info["erases"][wire]}')
                    out += [l]+replacement+['POP_CONDITION'];active.difference_update(info['released'])
                    rec.update(changed=True,new=replacement,proof=proof,local_measurements=info['local_measurements'])
                    records.append(rec);print('BLOCK_CHANGE',i,end,'saved',rec['old_toffolis'],'new',len(replacement),'seconds',round(time.time()-t0,2),flush=True)
                    i=end+1;continue
            rec.update(changed=False,reason=reason,proof=proof);records.append(rec)
            print('BLOCK_SKIP',i,end,reason,'seconds',round(time.time()-t0,2),flush=True)
        out.append(l)
        if op not in ['REGISTER','APPEND_TO_REGISTER','INFO_TAG']:active.update(w)
        if op=='PUSH_CONDITION':stack.append(q.copy())
        elif op=='POP_CONDITION':assert stack.pop()==q,i
        else:advance(q,l)
        if op=='HMR':active.remove(w[0])
        i+=1
    assert not stack and q==initial
    return out,dict(full_domain_inputs=N,blocks=records,changed=sum(r['changed']for r in records),
                    saved_static_toffolis=sum(r['old_toffolis']for r in records if r['changed']))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    src=Path(a.input);out,report=transform(src.read_text().splitlines());p=Path(a.output);p.with_suffix('.kmx').write_text('\n'.join(out)+'\n')
    c=km.Circuit('\n'.join(out)+'\n');c.to_file(p.with_suffix('.kmb'),format='kmb');s=c.operation_statistics()
    report.update(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),
                  source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),sha256=hashlib.sha256(p.with_suffix('.kmb').read_bytes()).hexdigest())
    p.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k!='blocks'},flush=True)
if __name__=='__main__':main()
