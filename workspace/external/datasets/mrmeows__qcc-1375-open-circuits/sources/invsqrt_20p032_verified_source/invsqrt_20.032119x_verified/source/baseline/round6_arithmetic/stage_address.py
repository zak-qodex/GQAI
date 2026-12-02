#!/usr/bin/env python3
"""Retire one address bootstrap helper before producing the eighth output.

The first seven transformed address bits reuse the frozen shared products.
The final bit is decoded in the larger span that includes those seven bits.
All independent HMR phase coefficients are checked on every legal input.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/'round6_arithmetic'),str(ROOT/'qubit')]
import refine_l6_extensions as E
import refine_l6_joint as J
from implicit_curvature import parity_product_gates,phase_parity_product
L,R=E.L,E.R
REPORT=ROOT/'round4_root/l5_shared51_late25.logical_build.json'
SOURCE=ROOT/'round6_arithmetic/l6_regroup5_f0_joint.logical.kmx'

def context():
    report=json.loads(REPORT.read_text())['structural']['address']
    cert=report['joint_certificate'];mapping={int(k):v for k,v in report['coefficient_wire_map'].items()}
    phys=lambda q:mapping.get(q,q)
    table=json.loads((ROOT/'qubit/tables.json').read_text())
    values={phys(q):sum(int(v)<<i for i,v in enumerate(table[str(q)]['values']))for q in mapping if q<1000}
    for h in cert['helpers']:
        values[phys(h['target'])]=L.parity([phys(q)for q in h['left']],values,L.MASK)&L.parity([phys(q)for q in h['right']],values,L.MASK)
    addr={14+j:sum(((a>>j)&1)<<a for a in range(256))for j in range(8)}
    for step in cert['decode_steps']:
        if 'relation'in step:
            r=step['relation'];values[r['target']]=L.parity(r['function'],addr,L.MASK)
    return cert,mapping,values

def physical_products(cert,mapping,omit=None):
    out=[];phys=lambda q:mapping.get(q,q)
    for p in cert['joint_products']:
        targets=[t for t in p['targets']if t!=omit]
        if not targets:continue
        target,*others=targets;fan=[f'CX q{target} q{q}'for q in others]
        out+=fan+parity_product_gates(target,[phys(q)for q in p['left']],[phys(q)for q in p['right']],[])+fan
    for s in cert['decode_steps']:
        if 'relation'not in s:continue
        r=s['relation'];target=r['target']
        if target==omit:continue
        if r['constant']:out.append(f'X q{target}')
        out+=[f'CX q{phys(q)} q{target}'for q in r['linear']]
    return out

def helper_erase(helper,mapping):
    phys=lambda q:mapping.get(q,q)
    return [f'HMR q{phys(helper["target"])} b339','PUSH_CONDITION if b339']+phase_parity_product([phys(q)for q in helper['left']],[phys(q)for q in helper['right']],[])+['POP_CONDITION']

def make(seconds,trials):
    cert,mapping,values=context();candidates=[]
    for target in range(14,22):
        first_cost=sum(any(t!=target for t in p['targets'])for p in cert['joint_products'])
        for h in cert['helpers']:
            helper=mapping[h['target']]
            rel=L.exact_quadratic(values,target,values[target],[target,helper])
            candidates.append((first_cost+rel['toffolis']+3,target,helper,rel,first_cost))
    candidates.sort(key=lambda x:x[:3]);best=None;records=[]
    for initial,target,helper,rel,first_cost in candidates[:trials]:
        form=dict(name=f'last_address_{target}_erase_{helper}',variables=rel['variables'],targets=[target],
                  joint_products=[dict(left=u,right=v,targets=[target])for u,v in rel['products']],
                  affine=[dict(target=target,linear=[q for q in rel['linear']if q!=-1],constant=-1 in rel['linear'])],toffolis=rel['toffolis'])
        refined=R.refine(values,form,seconds);cost=first_cost+refined['toffolis']+3
        record=dict(postponed_target=target,erased_helper=helper,first_products=first_cost,
                    last_decoder=refined,new_toffolis=cost,old_toffolis=51,initial_total=initial)
        records.append(record)
        if best is None or cost<best['new_toffolis']:best=record
        print('STAGED',target,helper,'TOTAL',cost,flush=True)
        if cost<=51:break
    best['tested_candidates']=len(records);best['ranked_initial_costs']=[list(c[:3])for c in candidates]
    return best

def run_phase(entry,lines):
    state=entry[:];full=(1<<E.N)-1;bits={};phase={};stack=[]
    def add(label,value):phase[label]=phase.get(label,0)^value
    for line in lines:
        p=line.split();op=p[0];q=L.qs(line)
        if op=='PUSH_CONDITION':stack.append((bits.get(p[2],p[2]),state[:]));continue
        if op=='POP_CONDITION':assert stack.pop()[1]==state;continue
        label=bits.get(p[-1],p[-1])if' if 'in line else stack[-1][0]if stack else None
        if op=='HMR':
            assert label is None;label=f'helper_q{q[0]}';bits[p[2]]=label;add(label,state[q[0]]);state[q[0]]=0
        elif op=='NEG':add(label,full)
        elif op=='Z':add(label,state[q[0]])
        elif op=='CZ':add(label,state[q[0]]&state[q[1]])
        elif op=='X':state[q[0]]^=full
        elif op=='CX':state[q[1]]^=state[q[0]]
        elif op=='CCX':state[q[2]]^=state[q[0]]&state[q[1]]
        elif op=='R':assert state[q[0]]==0
        else:raise AssertionError(line)
    assert not stack
    return state,{k:v for k,v in phase.items()if v}

def transform(lines,selected):
    cert,mapping,_=context();target=selected['postponed_target'];helper=selected['erased_helper']
    frame=[f'CX q{s["cx"][0]} q{s["cx"][1]}'for s in cert['decode_steps']if'cx'in s]
    repairs=[f'Z q{q} if b{331+q-14}'for q in range(14,22)]
    helpers=list(reversed(cert['helpers']))
    original=physical_products(cert,mapping)+frame+repairs+sum((helper_erase(h,mapping)for h in helpers),[])
    found=[i for i in range(len(lines)-len(original)+1)if lines[i:i+len(original)]==original]
    assert len(found)==1,found
    start=found[0];stop=start+len(original)
    early=next(h for h in helpers if mapping[h['target']]==helper)
    new=physical_products(cert,mapping,target)+helper_erase(early,mapping)+J.gates(selected['last_decoder'])+frame+repairs+sum((helper_erase(h,mapping)for h in helpers if h!=early),[])
    entry=E.states_at(lines,start)
    oldstate,oldphase=run_phase(entry,original);newstate,newphase=run_phase(entry,new)
    assert oldstate==newstate and oldphase==newphase
    out=lines[:start]+new+lines[stop:]
    return out,dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=E.N,start=start,stop=stop,
                    old_toffolis=51,new_toffolis=selected['new_toffolis'],
                    postponed_target=target,erased_helper=helper,all_wire_gate_identity=True,
                    all_independent_measurement_phase_coefficients_equal=True,
                    source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
                    output_sha256=hashlib.sha256(('\n'.join(out)+'\n').encode()).hexdigest())

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',type=Path,default=SOURCE)
    ap.add_argument('--output',type=Path,default=Path('/dev/shm/invsqrt_3643313ad9c4/arithmetic/staged_address'))
    ap.add_argument('--certificate',type=Path);ap.add_argument('--seconds',type=float,default=3);ap.add_argument('--trials',type=int,default=8)
    a=ap.parse_args();cert=json.loads(a.certificate.read_text())if a.certificate else make(a.seconds,a.trials)
    a.output.with_suffix('.certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
    out,proof=transform(a.input.read_text().splitlines(),cert)
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(out)+'\n');a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print('RESULT',json.dumps(proof),flush=True)

if __name__=='__main__':main()
