#!/usr/bin/env python3
"""Temporarily park two normalization flags during the main coefficient QROM.
The supplied high-word phase and arithmetic remain unchanged. A four-Toffoli
park/unpark bridge shrinks the QROM's flag workspace from four to two wires.
The random HMR outcomes control phase repairs only.
"""
from pathlib import Path
import argparse,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qubit'))
import optimize_memory as M

def transform(L,one=False):
 start=L.index('X q22',200)
 rot=next(i for i,l in enumerate(L) if l.startswith('Z_POW '))
 end1=max(i for i in range(start,rot) if L[i].startswith('CSWAP q41 '))
 stop=max(i for i in range(start,end1) if L[i].startswith('CX q41 '))
 copy=M.qs(L[stop])[1]
 if L[stop-1]==f'R q{copy}':stop-=1
 assert not any(set(M.qs(l))&{0,1,2,41,42,43,44} for l in L[start:stop])
 m=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 park=['CX q43 q44','CX q44 q0','CX q43 q0',f'HMR q43 b{m}','X q0',f'CZ q44 q0 if b{m}','X q0','R q43','X q42','X q44','CCX q42 q44 q43','X q43','X q42','X q44','CX q42 q1','CX q44 q2',f'HMR q42 b{m}',f'CZ q43 q1 if b{m}',f'HMR q44 b{m}',f'CZ q43 q2 if b{m}']
 unpark=['R q42','CCX q43 q1 q42','R q44','CCX q43 q2 q44',f'HMR q43 b{m}',f'Z q42 if b{m}',f'Z q44 if b{m}',f'CZ q42 q44 if b{m}','CX q42 q1','CX q44 q2','R q43','X q0','CCX q44 q0 q43','X q0','CX q43 q44','CX q44 q0']
 if one:
  park=park[:7]
  unpark=['R q43','X q0','CCX q44 q0 q43','X q0','CX q43 q44','CX q44 q0']
 return L[:start]+park+L[start:stop]+unpark+L[stop:],dict(source_lookup_start=start,source_lookup_stop=stop,extra_toffolis=1 if one else 4,temporary_bits=[43] if one else [42,44],new_measurement=m,one_flag=one)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--one',action='store_true');a=ap.parse_args();L=Path(a.input).read_text().splitlines();out,meta=transform(L,a.one);p=Path(a.output);p.write_text('\n'.join(out)+'\n');p.with_suffix('.json').write_text(json.dumps(meta,indent=2));recolored,Q=M.recolor(out);p.with_name(p.stem+'_recolored.kmx').write_text('\n'.join(recolored)+'\n');import kickmix as km;c=km.Circuit('\n'.join(recolored)+'\n');c.to_file(p.with_suffix('.kmb'),format='kmb');print(meta,'Q',Q,'staticT',c.operation_statistics().num_toffoli_like)
