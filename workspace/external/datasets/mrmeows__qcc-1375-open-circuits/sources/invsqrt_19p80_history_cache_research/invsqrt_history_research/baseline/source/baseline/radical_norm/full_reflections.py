#!/usr/bin/env python3
"""All five normalization shifts in one reflection network, exact on legal x."""
from pathlib import Path
import argparse,json,re,hashlib
import reflections as R

def network(flags,q,axis,mask,reverse,n=22):
    full=(1<<R.N)-1;weights=[(-1 if mask>>j&1 else 1)*2**j for j in range(5)]
    if reverse:weights=[-v for v in weights]
    axes=[axis]
    for w in weights:axes.append(axes[-1]+w)
    out=[];stages=[]
    for j in (range(5,-1,-1) if reverse else range(6)):
        c=flags[0] if j==0 else flags[4] if j==5 else flags[j]
        toggle=flags[j-1] if 0<j<5 else None
        if toggle is not None:out.append(f'CX q{toggle} q{c}');q[c]^=q[toggle]
        neg=((mask>>j)&1 if j<5 else 0)^((mask>>(j-1))&1 if j else 0)
        if neg:out.append(f'X q{c}');q[c]^=full
        count=0
        for a in range(n):
            b=(axes[j]-a)%n
            if a>=b:continue
            dif=q[a]^q[b];d=q[c]&dif
            if not d:continue
            if d==dif:out.append(f'SWAP q{a} q{b}')
            else:out.append(f'CSWAP q{c} q{a} q{b}');count+=1
            q[a]^=d;q[b]^=d
        if neg:out.append(f'X q{c}');q[c]^=full
        if toggle is not None:out.append(f'CX q{toggle} q{c}');q[c]^=q[toggle]
        stages.append(dict(stage=j,axis=axes[j],controlled_swaps=count))
    rot=mask%n;current=list(range(n));desired=[(j-rot)%n for j in range(n)]
    for j in range(n):
        if current[j]==desired[j]:continue
        k=current.index(desired[j]);out.append(f'SWAP q{j} q{k}');q[j],q[k]=q[k],q[j];current[j],current[k]=current[k],current[j]
    return out,stages

def transform(L,*,search=True,parameters=None):
    nq=1+max(map(int,R.QRE.findall('\n'.join(L))))
    swap_start=next(i for i,l in enumerate(L) if l.startswith('CSWAP '))
    norm_end=next(i for i,l in enumerate(L) if i>swap_start and l=='CX q21 q0')+1
    cut=next(i for i,l in enumerate(L[:swap_start]) if l=='HMR q40 b0')
    assert not any(45 in list(map(int,R.QRE.findall(l))) or 46 in list(map(int,R.QRE.findall(l))) for l in L[:norm_end])
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
    extra=['R q46','CX q21 q46']+[f'CX q{j} q46' for j in range(22,41)]
    extra += ['X q1','R q45','CCX q40 q1 q45','CX q45 q46',f'HMR q45 b{bit}',f'CZ q40 q1 if b{bit}','X q1']
    prefix=L[:cut]+extra+L[cut:swap_start]
    before=R.simulate(prefix,R.initial(nq));expected=R.simulate(L[:norm_end],R.initial(nq))
    assert before[46]==expected[21]
    interim=expected[:];interim[21]=(1<<R.N)-1;interim[46]=before[46]
    best=None
    choices=([(parameters['mask'],parameters['axis'],parameters['reverse'])] if parameters is not None else
             ((mask,axis,rev) for mask in range(32) for axis in range(22) for rev in [False,True]) if search else [(0,1,False)])
    for mask,axis,rev in choices:
        state=before[:];candidate,stages=network([46,41,42,43,44],state,axis,mask,rev)
        assert state==interim,(mask,axis,rev,'bad rotation')
        metric=(sum(l.startswith('CSWAP ') for l in candidate),len(candidate))
        if best is None or metric<best[0]:best=(metric,candidate,dict(mask=mask,axis=axis,reverse=rev,stages=stages))
    metric,candidate,params=best
    close=['X q21','CX q46 q21',f'HMR q46 b{bit}',f'Z q21 if b{bit}']
    assert R.simulate(prefix+candidate+close,R.initial(nq))==expected
    out=prefix+candidate+close+L[norm_end:]
    return out,dict(source_swap_start=swap_start,source_normalization_end=norm_end,extra_toffolis=1,
        old_controlled_swaps=sum(l.startswith('CSWAP ') for l in L[:norm_end]),new_controlled_swaps=metric[0],parameters=params,legal_inputs_certified=R.N)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--tail',action='store_true');ap.add_argument('--no-search',action='store_true');a=ap.parse_args()
    source=Path(a.input).read_text();out,report=transform(source.splitlines(),search=not a.no_search)
    if a.tail:out,report['tail']=R.replace_tail_pair(out)
    Path(a.output).write_text('\n'.join(out)+'\n');report['source_sha256']=hashlib.sha256(source.encode()).hexdigest()
    Path(a.output+'.json').write_text(json.dumps(report,indent=2)+'\n')
    import kickmix as km
    c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb')
    print(json.dumps(report,indent=2));print(c.num_qubits,c.operation_statistics())
if __name__=='__main__':main()
