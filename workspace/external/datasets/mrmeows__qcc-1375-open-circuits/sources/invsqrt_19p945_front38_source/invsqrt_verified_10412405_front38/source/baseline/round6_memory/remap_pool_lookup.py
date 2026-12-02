#!/usr/bin/env python3
"""Apply a frozen lookup in any exact coefficient-function wire frame."""
from pathlib import Path
import argparse,gzip,hashlib,json,re
import pool_lookup as L
D,B,km=L.D,L.B,L.km

def transform(lines,start,stop,certificate):
    old=certificate['original_block'];oldtable=D.ANF.truth(old,0,len(old))
    table=D.ANF.truth(lines,start,stop)
    assert sorted(oldtable.values())==sorted(table.values()),'Coefficient functions differ'
    inverse={v:q for q,v in table.items()};assert len(inverse)==len(table)
    mapping={q:q for q in range(22)}
    mapping.update({q:inverse[v]for q,v in oldtable.items()})
    touched=set(B.qs('\n'.join(lines[start:stop])))
    extras=sorted(touched-set(range(22))-set(table))
    oldextras=sorted(set(certificate['pool'])-set(oldtable))
    assert len(extras)>=len(oldextras),(extras,oldextras)
    mapping.update(dict(zip(oldextras,extras)))
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    new,proof=L.compile_lookup(oldtable,certificate['bootstrap'],certificate['pool'],0,Path('/tmp/unused_remap_pool'),0,bit,certificate['decoders'])
    new=[re.sub(r'\bq(\d+)\b',lambda m:f'q{mapping[int(m[1])]}',s)for s in new]
    proof['boundary']=D.phase_and_boundary_proof(lines,start,stop,new)
    proof['wire_mapping']=mapping
    return lines[:start]+new+lines[stop:],proof

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--start',type=int,required=True);ap.add_argument('--stop',type=int,required=True);ap.add_argument('--certificate',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    raw=a.input.read_text();certificate=json.loads(gzip.decompress(a.certificate.read_bytes()))
    lines,proof=transform(raw.splitlines(),a.start,a.stop,certificate);lines,allocation=B.recolor(lines)
    text='\n'.join(lines)+'\n';c=km.Circuit(text);stats=c.operation_statistics()
    a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    proof.update(Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),
                 source_sha256=hashlib.sha256(raw.encode()).hexdigest(),certificate_sha256=hashlib.sha256(a.certificate.read_bytes()).hexdigest(),circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print('RESULT',json.dumps({k:v for k,v in proof.items()if k not in('bootstrap','decoders','pool','wire_mapping')}),flush=True)

if __name__=='__main__':main()
