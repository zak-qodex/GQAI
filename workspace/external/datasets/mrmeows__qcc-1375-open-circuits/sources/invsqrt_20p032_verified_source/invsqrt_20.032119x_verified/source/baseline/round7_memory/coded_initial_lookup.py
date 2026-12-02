#!/usr/bin/env python3
"""Reconstruct the exact35-output coded lookup and post-inner L restoration."""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/'round6_memory')]
import coded_lword_park as C
import pool_lookup as L
B=L.B;F=L.F

def lookup_run(lines,initial,full):
    q=initial[:];events={};current={};number=0
    for line in lines:
        p=line.split();op=p[0];w=B.qs(line)
        if op=='X':q[w[0]]^=full
        elif op=='CX':q[w[1]]^=q[w[0]]
        elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
        elif op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        elif op=='R':assert q[w[0]]==0,line
        elif op=='HMR':current[p[2]]=number;events[number]=q[w[0]];number+=1;q[w[0]]=0
        elif op in ('Z','CZ','NEG'):
            assert p[-2]=='if',line
            events[current[p[-1]]]^=full if op=='NEG'else q[w[0]]if op=='Z'else q[w[0]]&q[w[1]]
        else:raise AssertionError(line)
    assert not any(events.values()),'Uncancelled independent measurement phase'
    return q,number

def encoded(state,direction):
    q=state[:];target=direction[0]
    for wire in direction[1:]:q[wire]^=q[target]
    q[target]=0;return q

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=ROOT/'round7_memory/source_joint.logical.kmx');ap.add_argument('--component',type=Path,default=ROOT/'round7_memory/l7_coded9.certificate.json');ap.add_argument('--pool',type=int,default=40);ap.add_argument('--seconds',type=float,default=1.5);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--certificate',type=Path);a=ap.parse_args()
    raw=a.input.read_text();lines=raw.splitlines();component=json.loads(a.component.read_text());assert hashlib.sha256(raw.encode()).hexdigest()==component['source_sha256']
    start,stop=241,7414;front_start,front_stop,late=component['start'],component['stop'],component['late'];direction=component['direction'];target=direction[0]
    assert not any(set(direction)&set(B.qs(s))for s in lines[stop:front_start]+lines[front_stop:late])
    table=L.D.ANF.truth(lines,start,stop)
    for wire in direction[1:]:table[wire]^=table[target]
    table.pop(target);assert len(table)==35
    initial=json.loads(gzip.decompress((ROOT/'round6_memory/subspace35_refined.proof.json.gz').read_bytes()))
    frozen=json.loads(gzip.decompress(a.certificate.read_bytes()))if a.certificate else None
    features=frozen['lookup']['bootstrap']if frozen else initial['bootstrap']
    touched=set(B.qs('\n'.join(lines[start:stop])));extras=sorted(touched-set(range(22))-set(table))
    pool=frozen['lookup']['pool']if frozen else sorted(set(table)|set(extras[:a.pool-len(table)]));assert len(pool)==a.pool
    base={}
    for i,(q,v)in enumerate(sorted(table.items())):L.A.add(base,v,1<<i)
    warm=not L.A.reduce(base,int(initial['decoders'][0]['value'],16))[0]
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b',raw)))
    new,lookup=L.compile_lookup(table,features,pool,a.seconds,a.output,920644,bit,None if frozen is None else frozen['lookup']['decoders'],warm_first=warm)
    front=[s for relation in component['front_relations']for s in C.gates(relation)]
    restore=C.gates(component['late_relation'],target)+[f'CX q{target} q{q}'for q in direction[1:]]
    result=lines[:start]+new+lines[stop:front_start]+front+lines[front_stop:late]+restore+lines[late:]
    count=1+max(B.qs(raw));canonical=[0]*count
    for q,v in L.D.INPUTS.items():canonical[q]=v
    old_state,old_events=lookup_run(lines[start:stop],canonical,F);new_state,new_events=lookup_run(new,canonical,F)
    assert new_state==encoded(old_state,direction)
    oldbits={s.split()[2]for s in lines[start:stop]if s.startswith('HMR ')}
    for b in oldbits:
        use=next((s for s in lines[stop:]if b in s.split()),None)
        assert use is None or(use.startswith('HMR ')and use.split()[2]==b),use
    states=C.checkpoints(lines,[start,stop,front_start,front_stop,late])
    all_touched=set(B.qs('\n'.join(lines[start:stop]+new)))
    assert all(states[start][q]==0 for q in all_touched-set(L.D.INPUTS))
    assert C.run(states[start],new)==encoded(states[stop],direction)
    assert C.run(encoded(states[front_start],direction),front)==encoded(states[front_stop],direction)
    assert C.run(encoded(states[late],direction),restore)==states[late]
    assert [s for s in result if s.startswith('Z_POW ')]==[s for s in lines if s.startswith('Z_POW ')]
    text='\n'.join(result)+'\n';certificate=dict(source_sha256=hashlib.sha256(raw.encode()).hexdigest(),component=component,lookup=lookup,lookup_table={str(q):hex(v)for q,v in table.items()},
        status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=C.N,raw_addresses=256,original_lookup_outputs=36,new_lookup_outputs=35,
        old_lookup_toffolis=sum(s.startswith('CCX ')for s in lines[start:stop]),new_lookup_toffolis=lookup['toffolis'],front_toffolis=sum(s.startswith('CCX ')for s in front),late_toffolis=sum(s.startswith('CCX ')for s in restore),
        pool=len(pool),peak_lookup_functions=lookup['lookup_peak_function_wires'],old_independent_measurements=old_events,new_independent_measurements=new_events,all_measurement_phase_coefficients_zero=True,
        all_lookup_endpoints_match_encoded_frame=True,all_front_endpoints_match_encoded_frame=True,all_post_inner_wires_match_original=True,no_extra_coefficient_HMR_or_Z_repair=True,unchanged_fine_angles=True,
        output_sha256=hashlib.sha256(text.encode()).hexdigest())
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.with_suffix('.logical.kmx').write_text(text);a.output.with_suffix('.certificate.json.gz').write_bytes(gzip.compress((json.dumps(certificate,indent=2)+'\n').encode(),mtime=0))
    for suffix in ('.products.input','.products.result'):
        p=a.output.with_suffix(suffix)
        if p.exists():p.unlink()
    print('RESULT',json.dumps({k:v for k,v in certificate.items()if k not in('component','lookup','lookup_table')}),flush=True)

if __name__=='__main__':main()
