#!/usr/bin/env python3
"""Restore a Gidney carry where a formerly necessary MAJ/UMA trade has room.

The replacement uses one fewer Toffoli and one clean wire for the interval.
Every intervening quantum operand is compared on the full legal domain, and
its existing phase/measurement features are preserved. The new HMR has an
immediate exact CZ repair and a fresh, otherwise unused classical outcome.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['radical_norm','radical_phase','official/kickmix']]
import borrow_allocator as B
import address_probe as A
import kickmix as km

def step(q,line):
    op=line.split()[0];v=B.qs(line);full=(1<<A.N)-1
    if op in ('X','CX','CCX','R','HMR','CSWAP','SWAP'):
        assert ' if ' not in line,('conditional basis operation',line)
    if op=='X':q[v[0]]^=full
    elif op=='CX':q[v[1]]^=q[v[0]]
    elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
    elif op=='R':assert not q[v[0]],('nonzero reset',line)
    elif op=='HMR':q[v[0]]=0
    elif op=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]]
    elif op=='CSWAP':
        c,a,b=v;d=q[c]&(q[a]^q[b]);q[a]^=d;q[b]^=d
    else:assert op in ['Z','CZ','CCZ','NEG','Z_POW','BIT_INVERT','BIT_STORE0','BIT_STORE1'],line

def transform(lines,cap=66):
    source_hash=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
    records=[]
    while True:
        counts=B.live_count(lines);candidate=None
        for i in range(len(lines)-3):
            if not lines[i].startswith('CX ')or not lines[i+1].startswith('CX ')or not lines[i+2].startswith('CCX '):continue
            a,t=B.qs(lines[i]);a2,c=B.qs(lines[i+1])
            if a2!=a or lines[i+2]!=f'CCX q{t} q{c} q{a}' or len({a,t,c})!=3:continue
            for j in range(i+3,min(i+1000,len(lines)-2)):
                if lines[j:j+3]==[f'CCX q{t} q{c} q{a}',f'CX q{a} q{c}',f'CX q{c} q{t}']:
                    if max(counts[i:j+3])<cap:candidate=(i,j,a,t,c)
                    break
                if set(B.qs(lines[j]))&{t,c}or lines[j].startswith(('PUSH_CONDITION','POP_CONDITION',f'HMR q{a} ')):break
            if candidate:break
        if candidate is None:break
        i,j,a,t,c=candidate
        assert not any(l.startswith('SWAP ')for l in lines[:i]),'Native SWAP before packed-state checkpoint'
        d=1+max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))))
        bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
        front=[f'CX q{c} q{a}',f'CX q{c} q{t}',f'R q{d}',f'CCX q{a} q{t} q{d}',f'CX q{c} q{d}']
        mid=[re.sub(r'\bq'+str(a)+r'\b',f'q{d}',l)for l in lines[i+3:j]]
        back=[f'CX q{c} q{d}',f'HMR q{d} b{bit}',f'CZ q{a} q{t} if b{bit}',f'CX q{c} q{a}',f'CX q{a} q{t}']
        before=A.states_at(lines,i)+[0];old=before.copy();new=before.copy()
        for l in lines[i:i+3]:step(old,l)
        for l in front:step(new,l)
        for ol,nl in zip(lines[i+3:j],mid):
            ow,nw=B.qs(ol),B.qs(nl)
            assert [old[q]for q in ow]==[new[q]for q in nw],('operand feature differs',ol,nl)
            step(old,ol);step(new,nl)
        for l in lines[j:j+3]:step(old,l)
        step(new,back[0])
        assert new[d]==(new[a]&new[t]),'New measurement and repair functions differ'
        for l in back[1:]:step(new,l)
        assert old==new,'Complete-domain endpoint differs'
        replacement=front+mid+back
        record=dict(start=i,back=j,old_ops=j+3-i,new_ops=len(replacement),a=a,t=t,c=c,temporary=d,new_measurement=bit,saved_unconditional_toffolis=1,
                    old_peak=max(counts[i:j+3]),replacement_peak=max(counts[i:j+3])+1,verified_inputs=A.N,all_wires_equal=True,all_intermediate_operand_features_equal=True,hmr_repair_function_equal=True)
        lines=lines[:i]+replacement+lines[j+3:]
        assert max(B.live_count(lines))<=cap
        records.append(record)
    lines,allocation=B.recolor(lines)
    assert allocation['Q']<=cap
    return lines,dict(source_sha256=source_hash,cap=cap,changes=records,saved_unconditional_toffolis=len(records),allocation=allocation)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('input',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--cap',type=int,default=66);args=ap.parse_args()
    source=gzip.open(args.input,'rt').read()if args.input.suffix=='.gz'else args.input.read_text()
    lines,proof=transform(source.splitlines(),args.cap);text='\n'.join(lines)+'\n'
    output=args.output.with_suffix('.raw.kmx.gz');output.write_bytes(gzip.compress(text.encode(),mtime=0))
    c=km.Circuit(text);s=c.operation_statistics();proof.update(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),output_sha256=hashlib.sha256(text.encode()).hexdigest())
    args.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps({k:v for k,v in proof.items() if k!='allocation'},indent=2),flush=True)
if __name__=='__main__':main()
