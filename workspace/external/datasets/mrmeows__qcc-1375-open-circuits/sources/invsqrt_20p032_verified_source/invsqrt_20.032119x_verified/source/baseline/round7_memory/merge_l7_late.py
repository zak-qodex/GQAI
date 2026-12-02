#!/usr/bin/env python3
"""Joint exact seven-output late restoration on the native64 L7 lineage."""
from pathlib import Path
import argparse,hashlib,json,random,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/'round7_memory')]
import merged_all_release as R
S,C,I,B,L,G=R.S,R.C,R.I,R.B,R.L,R.G
A,J,F=S.A,S.J,S.F


def substitute(names):
    out=set()
    for q in names:out.symmetric_difference_update([q,46]if q in(25,62)else[q])
    return sorted(out)


def fit(trials,output):
    first=json.loads((ROOT/'round7_memory/l7_coded9.certificate.json').read_text())['late_relation']
    joint=json.loads((ROOT/'round6_arithmetic/l6_regroup5_f0_joint.certificate.json').read_text())
    last=json.loads((ROOT/'round5_phase/l6_exact.certificate.json').read_text())['late_L4']
    _,tables,values=S.S.load_tables()
    targets=[46,26,27]+last['targets'];goals=[tables[q]for q in(46,26,27)]+[L.D.parity(m,[tables[q]for q in last['targets']])for m in last['output_frame']]
    values.update(dict(zip(targets,goals)))
    products=[dict(left=u,right=v,targets=[46])for u,v in first['products']]
    for source in(joint['joint_products'],last['products']):
        products += [dict(left=substitute(p['left']),right=substitute(p['right']),targets=p['targets'])for p in source]
    variables=sorted(set(q for p in products for side in('left','right')for q in p[side])|set(targets[:-1]))
    pos={q:i for i,q in enumerate(variables)};n=len(variables);matrices=[[0]*n for _ in targets]
    for p in products:
        w=J.wedge(sum(1<<pos[q]for q in p['left']),sum(1<<pos[q]for q in p['right']),n)
        for target in p['targets']:
            j=targets.index(target);matrices[j]=[a^b for a,b in zip(matrices[j],w)]
    rng=random.Random(754117);best=None;names=lambda m:[q for i,q in enumerate(variables)if m>>i&1]
    for trial in range(trials):
        altered=[m[:]for m in matrices]
        frame=0 if trial<8 else rng.randrange(1<<21)
        for bit,(i,j)in enumerate((i,j)for i in range(7)for j in range(i)):
            if frame>>bit&1:altered[i]=[a^b for a,b in zip(altered[i],matrices[j])]
        factored=J.shared_factor(altered,n,rng,wide=True)
        if best is not None and len(factored)>=best['toffolis']:continue
        encoded=[dict(left=names(u),right=names(v),targets=[targets[j]for j in js])for u,v,js in factored]
        for p in encoded:
            stage=min(targets.index(q)for q in p['targets']);assert not set(p['left']+p['right'])&set(targets[stage:])
        affine=[]
        for j,target in enumerate(targets):
            v=goals[j]
            for p in encoded:
                if target in p['targets']:v^=S.parity(p['left'],values)&S.parity(p['right'],values)
            b={};A.add(b,F,1<<n)
            for i,q in enumerate(variables):
                if q not in targets[j:]:A.add(b,values[q],1<<i)
            bad,mask=A.reduce(b,v);assert not bad
            affine.append(dict(target=target,constant=bool(mask>>n&1),linear=names(mask)))
        cert=dict(targets=targets,variables=variables,products=encoded,affine=affine,toffolis=len(encoded),old_toffolis=52,
                  original_first=first,original_joint=joint,original_L4=last,trial=trial,triangular_frame=frame,raw_addresses=256)
        initial=[0]*1001
        for q,v in values.items():
            if q not in targets:initial[q]=v
        actual,ev=I.lookup_run(G.emit(cert),initial,F);expected=initial[:]
        for q,v in zip(targets,goals):expected[q]=v
        assert actual==expected and ev==0
        cert['all_pure_endpoint_wires_equal']=True;best=cert;output.with_suffix('.certificate.json').write_text(json.dumps(best,indent=2)+'\n')
        print('BEST',len(encoded),'old52','trial',trial,flush=True)
    return best


def transform(lines,cert):
    first=C.gates(cert['original_first'],46);joint=R.joint_gates(cert['original_joint']);last=R.l4_gates(cert['original_L4'])
    start,fstop,fmap=S.R.match(lines,first)
    jstart,jstop,jmap=S.R.match(lines,joint[1:])
    lstart,stop,lmap=S.R.match(lines,[s for i,s in enumerate(last)if i not in(0,1,166)])
    assert fstop<jstart and jstop==lstart
    mapping=dict(fmap)
    for blockmap in(jmap,lmap):
        for q,w in blockmap.items():assert mapping.get(q,w)==w,(q,mapping.get(q),w);mapping[q]=w
    unmix=R.renamed(['CX q46 q62','CX q46 q25'],mapping)
    assert lines[fstop:jstart]==unmix
    states=C.checkpoints(lines,[start,stop]);q=states[start]
    q=C.run(q,R.renamed(first,mapping)+unmix)
    for pattern,missing in((joint,[0]),(last,[0,1,166])):
        for i,s in enumerate(R.renamed(pattern,mapping)):
            if i in missing:assert q[B.qs(s)[0]]==0
            q=C.run(q,[s])
    assert q==states[stop]
    new=R.renamed(G.emit(cert)+['CX q46 q62','CX q46 q25']+cert['original_L4']['unmix'],mapping)
    actual,events=I.lookup_run(new,states[start],C.MASK);assert actual==states[stop]and events==0
    result=lines[:start]+new+lines[stop:]
    proof=dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=C.N,all_endpoint_wires_equal=True,no_new_qubits=True,
               no_measurement_or_phase_changes=True,no_physical_recoloring=True,start=start,stop=stop,new_stop=start+len(new),
               old_toffolis=52,new_toffolis=cert['toffolis'],mapping=mapping)
    return result,proof


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',type=Path,default=ROOT/'round7_root/phasecached64.kmx')
    ap.add_argument('--output',type=Path,default=ROOT/'round7_memory/native64_jointlate');ap.add_argument('--certificate',type=Path);ap.add_argument('--trials',type=int,default=32)
    a=ap.parse_args();cert=json.loads(a.certificate.read_text())if a.certificate else fit(a.trials,a.output)
    raw=a.input.read_text();lines,proof=transform(raw.splitlines(),cert);text='\n'.join(lines)+'\n';c=L.km.Circuit(text);stats=c.operation_statistics()
    a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    proof.update(Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),source_sha256=hashlib.sha256(raw.encode()).hexdigest(),output_sha256=hashlib.sha256(text.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print('RESULT',json.dumps(proof),flush=True)


if __name__=='__main__':main()
