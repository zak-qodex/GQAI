#!/usr/bin/env python3
"""Exact wider old-family carry-save groups, preserving every coefficient.

Specializes the frozen five-row component to eight or eleven rows. Removed
carry biases are literal bits in the final sparse merge. All endpoint and
phase-input values are certified on every legal x by the component checker.
"""
from pathlib import Path
import argparse,hashlib,json,sys,types
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['round6_arithmetic','official/kickmix']]
import regroup_low_outer as R
import kickmix as km


def sparse_constants(b,terms,target,sub=False):
    t=list(target);n=len(t)
    if not n:return
    if sub:b.x(km.array(t))
    c=b.alloc_qubits(max(0,n-2))
    def carry(i):return c[i-1]if i else None
    for i in range(n-2):
        a=terms.get(i);ci=carry(i);co=c[i]
        if a is True:
            if ci is None:b.cx(t[i],co)
            else:b.init_and(ci,t[i],co);b.cx(ci,co);b.cx(t[i],co)
        elif ci is None:
            if a is not None:b.init_and(a,t[i],co)
        elif a is not None:
            b.cx(ci,a);b.cx(ci,t[i]);b.init_and(a,t[i],co);b.cx(ci,co)
        else:b.init_and(ci,t[i],co)
    if n>1:
        i=n-2;a=terms.get(i);ci=carry(i)
        if a is True:
            if ci is None:b.cx(t[i],t[-1]);b.x(t[i])
            else:
                b.ccx(ci,t[i],t[-1]);b.cx(ci,t[-1]);b.cx(t[i],t[-1]);b.cx(ci,t[i]);b.x(t[i])
        elif ci is None:
            if a is not None:b.ccx(a,t[i],t[-1]);b.cx(a,t[i])
        elif a is not None:
            b.cx(ci,a);b.cx(ci,t[i]);b.ccx(a,t[i],t[-1]);b.cx(ci,t[-1]);b.cx(ci,a);b.cx(a,t[i])
        else:b.ccx(ci,t[i],t[-1]);b.cx(ci,t[i])
    if n-1 in terms:
        b.x(t[-1])if terms[n-1]is True else b.cx(terms[n-1],t[-1])
    for i in reversed(range(n-2)):
        a=terms.get(i);ci=carry(i);co=c[i]
        if a is True:
            if ci is None:b.cx(t[i],co);b.x(t[i])
            else:b.cx(ci,co);b.cx(t[i],co);b.del_and(ci,t[i],co);b.cx(ci,t[i]);b.x(t[i])
        elif ci is None:
            if a is not None:b.del_and(a,t[i],co);b.cx(a,t[i])
        elif a is not None:
            b.cx(ci,co);b.del_and(a,t[i],co);b.cx(ci,a);b.cx(a,t[i])
        else:b.del_and(ci,t[i],co);b.cx(ci,t[i])
    if len(c):b.free(c)
    if sub:b.x(km.array(t))


def specialize(rows):
    assert rows in [8,11]
    source=Path(R.__file__).read_text()
    if rows==8:
        k,lo,hi=12,38,44
        begin="['X q38','CX q59 q32','CCX q7 q32 q43','CX q59 q43','CX q59 q32']"
        end="['X q38','CX q31 q59','CCX q8 q59 q38','CX q31 q38','CX q31 q59']"
        terms="{0:True,2:True,5:q(38),6:q(44),8:q(37),9:q(42)}"
    else:
        k,lo,hi=15,37,42
        begin="['X q37','CX q29 q30','CCX q10 q30 q38','CX q29 q38','CX q29 q30']"
        end="['X q37','CX q53 q29','CCX q11 q29 q37','CX q53 q37','CX q53 q29']"
        terms="{0:True,2:True,5:True,8:q(37),9:q(42)}"
    repl={
        "['X q43','CX q34 q35','CCX q4 q35 q55','CX q34 q55','CX q34 q35']":begin,
        "['X q43','CX q33 q34','CCX q5 q34 q43','CX q33 q43','CX q33 q34']":end,
        "low[:9]":"low[:%d]"%k,
        "{0:True,2:q(43),3:q(56),5:q(38),6:q(44),8:q(37),9:q(42)}":terms,
        "row(4,False);row(3,False);bridge12(False)":";".join(f'row({i},False)'for i in reversed(range(3,rows)))+';bridge12(False)',
        "row(3,True);row(4,True)":";".join(f'row({i},True)'for i in range(3,rows)),
        "EXPECTED_L[:9]+[43]+([]if virtual_top else[56])":f"EXPECTED_L[:{k}]+[{lo}]+([]if virtual_top else[{hi}])",
        "literal_bias_physical_units=128":f"literal_bias_physical_units={128+512+(4096 if rows==11 else 0)}",
        "merged_rows=[4,3,2,1,0]":f"merged_rows={list(reversed(range(rows)))}",
        "removed_carry_positions=[7,8]":f"removed_carry_positions={[7,8,9,10]+([12,13] if rows==11 else [])}",
        "retained_carry_positions=[9,10,12,13,15,16]":f"retained_carry_positions={([12,13] if rows==8 else [])+[15,16]}",
        "top_identity='q56=NOR(q4,q43)'":f"top_identity='q{hi}=NOR(q{rows-1},q{lo})'",
    }
    for old,new in repl.items():
        assert source.count(old)==1,(old,source.count(old))
        source=source.replace(old,new)
    # Only component local references use q(43)/q(56)/q(4); QROM tables and
    # the surrounding original circuit are left untouched.
    a=source.index('def component(');z=source.index('\ndef check_classical_lifetimes',a)
    piece=source[a:z].replace('q(43)',f'q({lo})').replace('q(56)',f'q({hi})').replace('q(4)',f'q({rows-1})')
    # The sparse term dictionary above already uses final coordinate names.
    # In the8-row case replacing43/56 cannot touch it; the11-row case also
    # contains neither old coordinate, so no additional remapping occurs.
    source=source[:a]+piece+source[z:]
    module=types.ModuleType('wide_outer_specialized')
    module.__file__=str(ROOT/'round6_root/wide_outer_specialized.py')
    exec(compile(source,module.__file__,'exec'),module.__dict__)
    module.sparse_add=sparse_constants
    return module


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--rows',type=int,choices=[8,11],default=8)
    p.add_argument('--physical-top',action='store_true')
    p.add_argument('--swap-rows',default='f0')
    a=p.parse_args();mod=specialize(a.rows)
    swaps={(int(v[1:]),v[0]=='i')for v in a.swap_rows.split(',')if v}
    raw=a.input.read_text();out,proof=mod.transform(raw.splitlines(),not a.physical_top,False,swaps)
    text='\n'.join(out)+'\n';a.output.with_suffix('.logical.kmx').write_text(text)
    proof.update(source_sha256=hashlib.sha256(raw.encode()).hexdigest(),
                 specialization_source_sha256=hashlib.sha256(Path(R.__file__).read_bytes()).hexdigest(),
                 logical_sha256=hashlib.sha256(text.encode()).hexdigest(),rows=a.rows)
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2),flush=True)


if __name__=='__main__':main()
