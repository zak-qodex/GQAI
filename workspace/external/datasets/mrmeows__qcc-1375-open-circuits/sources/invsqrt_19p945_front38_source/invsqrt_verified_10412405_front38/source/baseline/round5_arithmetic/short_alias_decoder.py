#!/usr/bin/env python3
"""Bounded exact probe for the last q18/q19 decoder overlap."""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'round5_arithmetic')]
import inplace_alias_decoder as D


def apply_frozen_certificate(lines,cert):
    assert hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()==cert['source_sha256']
    start,stop=cert['start'],cert['stop'];old,target=cert['in_place_target'],cert['original_target']
    assert lines[stop]=='HMR q19 b336'
    fix=cert['removed_repair']['line'];assert lines[fix]=='Z q23 if b336'
    def rename(m):
        q=int(m[1]);return 'q'+str(target if q==old else old if q==target else q)
    out=lines[:start]+cert['gates']+['HMR q27 b337']
    out +=[re.sub(r'\bq(\d+)\b',rename,line)for i,line in enumerate(lines[stop+1:],stop+1)if i!=fix]
    assert not any(re.search(r'\bb336\b',line)for line in out)
    # These names are also final input slots.  The global role permutation
    # must be undone after the original routing; this SWAP is three CNOTs.
    out.append('SWAP q18 q19')
    return out


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--seconds',type=float,default=0);ap.add_argument('--exclude-wire',type=int);a=ap.parse_args()
    D.OLD,D.TARGET,D.BIT=19,18,336
    start,stop=9682,9693
    source=gzip.open(ROOT/'round5_memory/both_late66.raw.kmx.gz','rt').read();lines=source.splitlines()
    assert lines[start]=='CX q27 q19' and lines[stop]=='HMR q19 b336'
    assert lines[9690]=='HMR q27 b337'
    before=D.states_at(lines,start)
    pure=[l for i,l in enumerate(lines[start:stop],start)if i!=9690]
    after=D.run_block(before,pure)
    assert before[18]==0 and all(after[q]==before[q]for q in range(len(before))if q!=18)
    base={};D.A.add(base,D.FULL,0);variables=[]
    for q in range(len(before)):
        if q in [18,19,a.exclude_wire]:continue
        rem,_=D.A.add(base,before[q],0)
        if rem:variables.append(q)
    path=ROOT/'round5_arithmetic/inplace19_short.json'
    cert,meta=D.fit(before,after,variables,path,a.seconds)
    if cert is None or cert['toffolis']>2:
        print('NEGATIVE_BOUND',json.dumps(dict(meta,best=cert)),flush=True)
        path.with_suffix('.probe.json').write_text(json.dumps(dict(meta,best=cert),indent=2)+'\n');return
    gates=D.decoder_gates(cert);actual=D.run_block(before,gates)
    expected=after[:];expected[19],expected[18]=after[18],0
    assert actual==expected
    uses=[(i,l)for i,l in enumerate(lines)if re.search(r'\bb336\b',l)]
    assert uses==[(9693,'HMR q19 b336'),(20974,'Z q23 if b336')]
    assert not any(l.startswith('SWAP ')for l in lines[:20974])
    repair=D.states_at(lines,20974);assert repair[23]==before[19]
    proof=dict(status='PASS',full_domain_inputs=D.N,pure_block_all_other_wires_restored=True,
               in_place_gates_match=True,retained_q27_hmr_has_identical_parent=True,
               removed_hmr_parent_equals_deferred_phase_function=True,no_new_measurements=True)
    cert.update(start=start,stop=stop,source_sha256=hashlib.sha256(source.encode()).hexdigest(),
                original_target=18,in_place_target=19,gates=gates,proof=proof,
                retained_hmr='HMR q27 b337',removed_hmr='HMR q19 b336',
                removed_repair=dict(line=20974,text='Z q23 if b336'),future_role_swap=[18,19])
    path.write_text(json.dumps(cert,indent=2)+'\n');path.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print('CERTIFICATE',path,'PRODUCTS',cert['toffolis'],json.dumps(proof),flush=True)


if __name__=='__main__':main()
