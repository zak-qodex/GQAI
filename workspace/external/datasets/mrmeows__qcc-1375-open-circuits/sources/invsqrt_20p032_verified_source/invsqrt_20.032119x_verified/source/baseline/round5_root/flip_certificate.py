"""Exact quadratic tensor flips, retaining the full reversible address map."""
from pathlib import Path
import argparse,copy,json,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase')]
from address_probe import LW
VARIABLES=LW+[1000,1001,1002]
def mask(names):return sum(1<<VARIABLES.index(q) for q in names)
def names(bits):return [q for j,q in enumerate(VARIABLES) if bits>>j&1]
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,default=ROOT/'round4_root/address_joint_experiment.json');ap.add_argument('--output',type=Path,required=True);ap.add_argument('--seconds',type=float,default=45);ap.add_argument('--seed',type=int,default=5123001);a=ap.parse_args()
    cert=json.loads(a.source.read_text());terms=[];diagonal=[0]*8
    for p in cert['joint_products']:
        u,v=mask(p['left']),mask(p['right']);o=sum(1<<(q-14) for q in p['targets']);terms.append((u,v,o))
        for j in range(8):
            if o>>j&1:diagonal[j]^=u&v
    source=a.output.with_suffix('.input');result=a.output.with_suffix('.result')
    source.write_text(str(len(terms))+'\n'+'\n'.join(' '.join(map(str,t)) for t in terms)+'\n')
    subprocess.run([str(ROOT/'round5_root/flip_search'),str(source),str(result),str(a.seconds),str(a.seed)],check=True)
    rows=result.read_text().splitlines();new=[tuple(map(int,line.split())) for line in rows[1:]]
    # Check every independent quadratic monomial and account for all diagonals.
    def tensor(terms):
        t={}
        for u,v,o in terms:
            for i in range(len(VARIABLES)):
                for j in range(i+1,len(VARIABLES)):
                    if ((u>>i&1)&(v>>j&1))^((u>>j&1)&(v>>i&1)):t[i,j]=t.get((i,j),0)^o
        return {k:v for k,v in t.items() if v}
    assert tensor(terms)==tensor(new),'Tensor rewrite changed a quadratic coefficient'
    out=copy.deepcopy(cert);out['joint_products']=[dict(left=names(u),right=names(v),targets=[14+j for j in range(8) if o>>j&1]) for u,v,o in new]
    relations=[s['relation'] for s in out['decode_steps'] if 'relation' in s]
    for j,r in enumerate(relations):
        delta=diagonal[j]
        for u,v,o in new:
            if o>>j&1:delta^=u&v
        r['linear']=names(mask(r['linear'])^delta)
        r['products']=[[names(u),names(v)] for u,v,o in new if o>>j&1]
        r['toffolis']=len(r['products'])
    out.update(total_toffolis=3+len(new),independent_toffolis=3+sum(r['toffolis'] for r in relations),tensor_flip_source=str(a.source),tensor_flip_seed=a.seed,tensor_flip_seconds=a.seconds)
    a.output.write_text(json.dumps(out,indent=2)+'\n');print('TOTAL',out['total_toffolis'],flush=True)
if __name__=='__main__':main()
