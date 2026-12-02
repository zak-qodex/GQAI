"""Use conditionally clean normalized inputs as the streamed phase delays.

The shift1 delay is accessed only by CSWAP controlled by f1. Normalized
input q0 is zero whenever f1=1. The two shift2 delays are accessed only
under f2, and inputs q2/q3 are zero whenever f2=1. Their inactive-branch
values are untouched. Flushing the stream restores each borrowed input.
The borrowed inputs are NEVER measured. Flag-product repairs afterward
use the original read scratch plus a short clean helper lifetime.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d) for d in ['radical_phase','radical_norm','round5_phase']]
import address_probe as A
import borrow_allocator as B
import stream_two_shifts as V

MAP={69:2,73:3,75:0}
FLAGS=[41,64,60,65]
SCRATCH=[69,73,75,74]
BORROW=[2,3,0]

def symbolic_run(lines,word,e):
    dirty=sorted(BORROW);constant=1<<(len(word)+len(dirty))
    allwires=set(word+FLAGS+SCRATCH+dirty)
    state={q:0 for q in allwires}
    state.update({w:1<<i for i,w in enumerate(word)})
    state.update({f:constant if e>>i&1 else 0 for i,f in enumerate(FLAGS)})
    for i,q in enumerate(dirty):
        active=(e&1) if q==0 else(e&2)
        state[q]=0 if active else 1<<(len(word)+i)
    initial=state.copy();bits={};phase={};features=[]
    def product(a,b):
        if a in (0,constant):return b if a else 0
        if b in (0,constant):return a if b else 0
        if a==b:return a
        raise AssertionError(('nonlinear data product',a,b))
    for l in lines:
        op=l.split()[0];w=B.qs(l)
        if op=='HMR':
            b=int(re.findall(r'\bb(\d+)\b',l)[0]);bits[b]={b};phase[b]=state[w[0]];state[w[0]]=0
        elif op=='X':state[w[0]]^=constant
        elif op=='CX':state[w[1]]^=state[w[0]]
        elif op=='CCX':state[w[2]]^=product(state[w[0]],state[w[1]])
        elif op=='CSWAP':
            z=product(state[w[0]],state[w[1]]^state[w[2]]);state[w[1]]^=z;state[w[2]]^=z
        elif op=='Z_POW':features.append((l.split()[2],state[w[0]]))
        elif op in ['Z','CZ','NEG']:
            b=int(re.findall(r'\bb(\d+)\b',l)[0]);v=constant if op=='NEG'else state[w[0]]if op=='Z'else product(state[w[0]],state[w[1]])
            for m in bits[b]:phase[m]^=v
        elif op=='BIT_INVERT':
            a,b=map(int,re.findall(r'\bb(\d+)\b',l));bits[a]^=bits[b]
        elif op=='R':assert not state[w[0]]
        else:raise AssertionError(l)
    return initial,state,features,{b:v for b,v in phase.items()if v}

def numeric(initial,lines):
    q=list(initial);full=(1<<A.N)-1;features=[]
    for l in lines:
        op=l.split()[0];w=B.qs(l)
        if op in ['HMR','R']:
            if op=='R':assert not q[w[0]]
            q[w[0]]=0
        elif op=='X':q[w[0]]^=full
        elif op=='CX':q[w[1]]^=q[w[0]]
        elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
        elif op=='CSWAP':
            z=q[w[0]]&(q[w[1]]^q[w[2]]);q[w[1]]^=z;q[w[2]]^=z
        elif op=='Z_POW':features.append((l.split()[2],q[w[0]]))
    return q,features

def transform(lines):
    pivot=lines.index('CSWAP q64 q74 q69')
    start=next(i for i in range(pivot,-1,-1)if lines[i]=='CX q46 q74')
    rotations=[i for i in range(start,len(lines))if lines[i].startswith('Z_POW ')]
    assert len(rotations)==29
    loop_end=rotations[-1]+2
    assert lines[loop_end-1].startswith('HMR q74 ')
    residues=lines[loop_end:loop_end+3]
    assert [B.qs(l)[0]for l in residues]==[69,73,75] and all(l.startswith('HMR ')for l in residues)
    # The sixth and last flag helper is f2*f8, with read q74 as target.
    last_helper=next(i for i in range(loop_end+3,len(lines))if lines[i]=='CCX q64 q65 q74')
    last_hmr=next(i for i in range(last_helper+1,len(lines))if lines[i].startswith('HMR q74 '))
    stop=last_hmr+2
    assert lines[last_hmr+1].startswith('CZ q64 q65 if b')
    old=lines[start:stop]
    prefix=[B.QRE.sub(lambda m:'q'+str(MAP.get(int(m[1]),int(m[1]))),l)for l in lines[start:loop_end]]
    new=prefix+lines[loop_end+3:stop]
    assert not any(l.startswith('HMR ')and B.qs(l)[0]in BORROW for l in new)
    for l in residues:
        bit=l.split()[2]
        assert not any(bit in later.split()for later in lines[loop_end+3:]),('residue outcome is read',bit)
    word=V.outer_runs(lines)[0][2][1:]
    checks=[]
    for e in range(11):
        initial,oldstate,oldfeatures,oldphase=symbolic_run(old,word,e)
        initial2,newstate,newfeatures,newphase=symbolic_run(new,word,e)
        assert initial==initial2==oldstate==newstate
        assert oldfeatures==newfeatures
        assert not oldphase and not newphase
        checks.append(dict(exponent=e,all_word_assignments=1<<len(word),
                           arbitrary_inactive_borrowed_inputs=[q for q in BORROW if not((e&1)if q==0 else(e&2))],
                           all_features_equal=True,all_basis_wires_restored=True,all_HMR_phase_coefficients_zero=True))
    state=A.states_at(lines,start)
    assert all(not state[q]for q in SCRATCH)
    assert not(state[0]&state[41]) and not(state[2]&state[64]) and not(state[3]&state[64])
    full=(1<<A.N)-1;invalid=0
    for e in range(11,16):
        selected=full
        for i,q in enumerate(FLAGS):selected &= state[q]if e>>i&1 else full^state[q]
        invalid|=selected
    assert not invalid
    oldstate,oldfeatures=numeric(state,old);newstate,newfeatures=numeric(state,new)
    assert oldstate==newstate and oldfeatures==newfeatures
    result=lines[:start]+new+lines[stop:]
    oldlive=B.live_count(lines);newlive=B.live_count(result)
    report=dict(start=start,stop=stop,new_stop=start+len(new),borrowed_delays={str(k):v for k,v in MAP.items()},
                no_borrowed_input_measurements=True,full_domain_precondition_and_feature_check=A.N,
                preconditions=['q0 & q41 = 0','q2 & q64 = 0','q3 & q64 = 0'],
                symbolic_proof=checks,old_phase_peak=max(oldlive[start:stop]),new_phase_peak=max(newlive[start:start+len(new)]),
                old_global_peak=max(oldlive),new_global_peak=max(newlive),
                old_toffolis=sum(l.startswith(('CCX ','CSWAP '))for l in old),new_toffolis=sum(l.startswith(('CCX ','CSWAP '))for l in new),
                source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest())
    return result,report

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    src=Path(a.input);out,proof=transform(src.read_text().splitlines());p=Path(a.output);p.write_text('\n'.join(out)+'\n');p.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps({k:v for k,v in proof.items()if k!='symbolic_proof'},indent=2),flush=True)
if __name__=='__main__':main()
