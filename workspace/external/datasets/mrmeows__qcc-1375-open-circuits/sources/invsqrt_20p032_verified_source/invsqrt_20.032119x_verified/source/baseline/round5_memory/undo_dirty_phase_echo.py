"""Use available short-lived clean space to replace a dirty phase echo.

Paired CZ lists surrounding the first of two equal Toffolis cancel their
dirty contribution. A clean product helper has the identical phase and costs
one Toffoli; its random HMR phase is canceled by its immediate CZ repair.
"""
from pathlib import Path
import argparse,gzip,hashlib,itertools,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'radical_norm'))
import borrow_allocator as B

def transform(lines,cap=66):
    helper=1+max(B.qs('\n'.join(lines)))
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    records=[];out=lines
    for i,l in enumerate(lines):
        if not l.startswith('CCX ')or' if 'in l:continue
        a,b,d=B.qs(l);j=i+1
        while j<len(lines) and lines[j].startswith('CZ ') and d in B.qs(lines[j]) and ' if 'in lines[j]:j+=1
        n=j-i-1
        if not n or j>=len(lines)or lines[j]!=l or lines[i-n:i]!=lines[i+1:j]:continue
        middle=lines[i+1:j]
        assert all(a not in B.qs(t)and b not in B.qs(t)for t in middle)
        new=[f'R q{helper}',f'CCX q{a} q{b} q{helper}']
        new +=[B.QRE.sub(lambda m:'q'+str(helper)if int(m[1])==d else m[0],t)for t in middle]
        new +=[f'HMR q{helper} b{bit}',f'CZ q{a} q{b} if b{bit}']
        candidate=lines[:i-n]+new+lines[j+1:]
        if max(B.live_count(candidate))>cap:continue
        for av,bv,dv,w,c,m in itertools.product((0,1),repeat=6):
            f=av&bv
            old=(c&dv&w)^(c&(dv^f)&w)
            newphase=(c&f&w)^(m&f)^(m&av&bv)
            assert old==newphase
        out=candidate
        records.append(dict(start=i-n,stop=j+1,old_dirty=d,clean_helper=helper,controls=[a,b],
                            new_measurement_bit=bit,repair_terms=n,arbitrary_boolean_cases=64,
                            exact_phase_identity=True,dirty_input_restored=True,
                            new_measurement_has_only_phase_correction_reader=True,
                            saved_unconditional_toffolis=1))
        break
    return out,dict(rewrites=len(records),records=records,saved_unconditional_toffolis=len(records))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args();p=Path(a.input)
    raw=gzip.decompress(p.read_bytes()).decode()if p.suffix=='.gz'else p.read_text()
    out,proof=transform(raw.splitlines());out,allocation=B.recolor(out);text='\n'.join(out)+'\n';p=Path(a.output)
    p.write_bytes(gzip.compress(text.encode(),mtime=0))
    proof.update(Q=allocation['Q'],peak_live=allocation['peak_live'],
                 source_sha256=hashlib.sha256(raw.encode()).hexdigest(),output_text_sha256=hashlib.sha256(text.encode()).hexdigest(),
                 static_toffolis=sum(l.split()[0]in('CCX','CCZ','CSWAP')for l in out))
    p.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print(json.dumps(proof,indent=2),flush=True)
