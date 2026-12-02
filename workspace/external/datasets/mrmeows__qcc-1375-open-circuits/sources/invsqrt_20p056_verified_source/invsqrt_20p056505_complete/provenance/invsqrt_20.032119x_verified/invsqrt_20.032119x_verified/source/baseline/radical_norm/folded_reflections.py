#!/usr/bin/env python3
"""Normalize in a 21-wire ring by folding out the known leading one."""
from pathlib import Path
import argparse, hashlib, json, re
import reflections as R
import full_reflections as F

def transform(lines):
    nq=1+max(map(int,R.QRE.findall('\n'.join(lines))))
    start=next(i for i,l in enumerate(lines) if l.startswith('CSWAP '))
    end=next(i for i,l in enumerate(lines) if i>start and l=='CX q21 q0')+1
    cut=next(i for i,l in enumerate(lines[:start]) if l=='HMR q40 b0')
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    extra=['CX q21 q46']+[f'CX q{j} q46' for j in range(22,41)]
    extra+=['X q1','CCX q40 q1 q45','CX q45 q46',f'HMR q45 b{bit}',f'CZ q40 q1 if b{bit}','X q1']
    prefix=lines[:cut]+extra+lines[cut:start]
    before=R.simulate(prefix,R.initial(nq));expected=R.simulate(lines[:end],R.initial(nq))
    # The rotated leading one is folded into bit zero for k>0.
    full=(1<<R.N)-1;interim=expected[:]
    interim[21]=before[21];interim[46]=before[46];interim[0]^=full^before[21]
    best=None
    for mask in range(32):
        for axis in range(21):
            for reverse in [False,True]:
                q=before[:];gates,stages=F.network([46,41,42,43,44],q,axis,mask,reverse,n=21)
                assert q==interim,(mask,axis,reverse)
                metric=(sum(g.startswith('CSWAP ') for g in gates),len(gates))
                if best is None or metric<best[0]:best=(metric,gates,dict(mask=mask,axis=axis,reverse=reverse,stages=stages))
    metric,gates,params=best
    close=['X q21','CX q21 q0',f'HMR q21 b{bit}',f'PUSH_CONDITION if b{bit}','NEG',
           'X q46','X q41','X q42','CX q43 q44','X q44',
           'CCX q46 q41 q45','CCX q45 q42 q47','CZ q47 q44',
           f'HMR q47 b{bit+1}',f'CZ q45 q42 if b{bit+1}',
           f'HMR q45 b{bit+1}',f'CZ q46 q41 if b{bit+1}',
           'X q44','CX q43 q44','X q42','X q41','X q46','POP_CONDITION',
           'CX q46 q21',f'HMR q46 b{bit}',f'Z q21 if b{bit}']
    assert R.simulate(prefix+gates+close,R.initial(nq))==expected
    out=prefix+gates+close+lines[end:]
    return out,dict(legal_inputs_certified=R.N,controlled_swaps=metric[0],extra_mean_toffolis=2,parameters=params)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    source=Path(a.input).read_text();out,report=transform(source.splitlines())
    p=Path(a.output);p.write_text('\n'.join(out)+'\n');report['source_sha256']=hashlib.sha256(source.encode()).hexdigest()
    p.with_suffix('.fold.json').write_text(json.dumps(report,indent=2)+'\n')
    import kickmix as km
    c=km.Circuit('\n'.join(out)+'\n');c.to_file(str(p.with_suffix('.kmb')),format='kmb')
    print(json.dumps(report,indent=2));print(c.num_qubits,c.operation_statistics())
