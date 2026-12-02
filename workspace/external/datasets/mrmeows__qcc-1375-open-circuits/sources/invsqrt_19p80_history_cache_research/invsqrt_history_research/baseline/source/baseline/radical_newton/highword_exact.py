"""Move the original calibrated high-word phase before the main lookup.

Exact 256-address certificate: the original high word H is represented as
floor((A - B*l)/16), l = x14+2*x15+4*x16, with a 32-entry (A,B) table on
x17..x21.  The centered numerator is computed with three signed-digit rows.
Only H bits0..4 need arithmetic; bits5..7 are the original exact implicit
relations. The original phase block, including flag parking, is unchanged.

The original low coefficient word and every phase angle remain unchanged.
"""
from pathlib import Path
import sys,re,json,argparse
import kickmix as km
sys.path.insert(0,str(Path(__file__).resolve().parent))
import signed_digit_helpers as A
import deferred_lookup as D
ROOT=Path(__file__).resolve().parents[1]
HQ=[57,58,37,67,38,39,76,40]

def fit():
    T=json.loads((ROOT/'qubit/tables.json').read_text())
    H=[sum(T[str(q)]['values'][a]<<j for j,q in enumerate(HQ)) for a in range(256)]
    rows=[];cert=[]
    for group in range(32):
        h=H[group*8:group*8+8];possible=[]
        for slope in range(18):
            lo=max((v<<4)+slope*k for k,v in enumerate(h));hi=min(((v+1)<<4)-1+slope*k for k,v in enumerate(h))
            for intercept in range(lo,hi+1):
                center=2*intercept-7*slope
                coarse=(center-7*slope)//64;res=center-64*coarse
                if 0<=res-7*slope and res+7*slope<256:
                    word=res | ((coarse&15)<<8) | (slope<<12)
                    possible.append((slope.bit_count()+res.bit_count(),word,intercept,slope,coarse,res))
        assert possible,group
        _,word,intercept,slope,coarse,res=min(possible)
        rows.append(word);cert.append(dict(group=group,A=intercept,B=slope,base=coarse,residual=res,original=h))
        for l in range(8):
            raw=res-slope*sum((2*((l>>i)&1)-1)*(1<<i) for i in range(3))
            low5=((raw+(coarse<<6))>>5)&31
            addr=group*8+l;e=(addr>>7)&1;x5=(addr>>5)&1;x6=(addr>>6)&1
            h4=(low5>>4)&1;h5=1^x6^(h4&x5);h6=e^(h5&x6);out=low5|(h5<<5)|(h6<<6)|128
            assert out==H[addr],(addr,out,H[addr])
    return rows,cert

def generator():
    table,cert=fit();b=km.CircuitBuilder();addr=b.create_quantum_register(8,name='address');r=b.alloc_qubits(8);hi=b.alloc_qubits(4);s=b.alloc_qubits(5)
    target=km.array(list(r)+list(hi)+list(s));b.init_lookup(table=table,address=addr[3:],target=target)
    def rows(inverse):
        for i in (reversed(range(3)) if inverse else range(3)):
            t=r[i:];b.cx(addr[i],t);A.folded_gadd(b,s,t,sub=inverse);b.cx(addr[i],t)
    rows(False);A.folded_gadd(b,r[6:],hi)
    h5=b.alloc_qubits(1)[0];b.init_and(hi[3],addr[5],h5);b.x(h5);b.cx(addr[6],h5)
    h6=b.alloc_qubits(1)[0];b.init_and(h5,addr[6],h6);b.cx(addr[7],h6)
    h7=b.alloc_qubits(1)[0];b.x(h7)
    output=[r[5],*hi,h5,h6,h7]
    b.z_pow(output[0],.125) # sole placeholder, replaced by original calibrated block
    b.x(h7);b.free(h7);b.cx(addr[7],h6);b.del_and(h5,addr[6],h6);b.free(h6)
    b.cx(addr[6],h5);b.x(h5);b.del_and(hi[3],addr[5],h5);b.free(h5)
    A.folded_gadd(b,r[6:],hi,sub=True);rows(True)
    bits=D.demolish(b,target);b.free(target);D.repair(b,addr[3:],table,bits,low_bits=2,anf=True)
    circ=b.finish_circuit();temp=ROOT/'radical_newton/highword_helper.kmx';circ.to_file(temp,format='kmx')
    text=temp.read_text().splitlines();nrot=[i for i,l in enumerate(text) if l.startswith('Z_POW')];assert len(nrot)==1
    qids=lambda ar:[int(str(q)[1:]) for q in ar]
    qmap=dict(zip(qids(addr),range(14,22)));qmap.update(dict(zip(qids(output),HQ)))
    fresh=78
    for q in range(circ.num_qubits):
        if q not in qmap:qmap[q]=fresh;fresh+=1
    return text,nrot[0],qmap,cert,circ.operation_statistics().num_toffoli_like

def transform(L):
    start=L.index('X q22',200);stop=next(i for i in range(start,len(L)-1) if L[i]=='R q59' and L[i+1]=='CX q41 q59');phase_end=L.index('HMR q57 b1',stop)
    assert L[phase_end:phase_end+8]==[f'HMR q{q} b{i+1}' for i,q in enumerate(HQ)]
    maxbit=max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))));gen,cut,qmap,cert,extra=generator()
    def mapline(l):
        l=re.sub(r'\bq(\d+)\b',lambda m:'q'+str(qmap[int(m[1])]),l)
        return re.sub(r'\bb(\d+)\b',lambda m:'b'+str(maxbit+1+int(m[1])),l)
    gen=[mapline(l) for l in gen]
    prefix=[l for l in gen[:cut] if not l.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG'))]
    suffix=[l for l in gen[cut+1:] if not l.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG'))]
    lookup=[];removed=[]
    for i,l in enumerate(L[start:stop],start):
        qs=list(map(int,re.findall(r'\bq(\d+)\b',l)));op=l.split()[0]
        if op in ['X','CX'] and qs[-1] in HQ:
            assert not any(q in HQ for q in qs[:-1]);removed.append((i,l))
        else:assert not any(q in HQ for q in qs),l;lookup.append(l)
    out=L[:start]+prefix+L[stop:phase_end]+suffix+lookup+L[phase_end+8:]
    # The old high-word erasure measurements are gone, so their deferred repair
    # terms are removed. Those classical bits had exactly one write in baseline.
    skip=[];clean=[];dropped=0
    for l in out:
        p=l.split()
        if p and p[0]=='PUSH_CONDITION':
            cond=any(p[-1]==f'b{i}' for i in range(1,9));skip.append(cond or (skip[-1] if skip else False))
            if skip[-1]:dropped+=1;continue
        elif p and p[0]=='POP_CONDITION':
            if skip.pop():dropped+=1;continue
        if skip and skip[-1]:dropped+=1;continue
        if re.search(r'\bif b[1-8]$',l):dropped+=1;continue
        clean.append(l)
    assert not skip
    old_angles=[l for l in L if l.startswith('Z_POW')];new_angles=[l for l in clean if l.startswith('Z_POW')];assert old_angles==new_angles
    return clean,dict(extra_toffolis=extra,removed_lookup_writes=len(removed),removed_phase_repair_ops=dropped,verified_addresses=256,table=cert,source_first_lookup=[start,stop],source_phase=[stop,phase_end],all_angles_unchanged=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',nargs='?',default=str(ROOT/'baseline.kmx'));ap.add_argument('output',nargs='?',default=str(ROOT/'radical_newton/early_highword.kmx'));a=ap.parse_args();out,report=transform(Path(a.input).read_text().splitlines());Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.json').write_text(json.dumps(report,indent=2));c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print({k:v for k,v in report.items() if k!='table'});print('Q',c.num_qubits,'staticToff',c.operation_statistics().num_toffoli_like)
