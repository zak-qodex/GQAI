"""Compose a locally phase-clean frontier and remove its old deferred repairs."""
from pathlib import Path
import argparse,json,re,hashlib,sys
ROOT=Path(__file__).resolve().parents[1]
B=ROOT/'source/baseline'
sys.path.insert(0,str(B/'official/kickmix'));import kickmix as km

def main():
    ap=argparse.ArgumentParser();ap.add_argument('interface',type=Path);ap.add_argument('component',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
    interface=json.loads(a.interface.read_text());certificate=json.loads(a.component.with_suffix('.json').read_text())
    assert certificate['status']=='EXACT_256_ADDRESS_FRONTIER_COMPONENT_PASS'
    assert certificate['all_256_quantum_endpoints_equal']and certificate['all_independent_measurement_phase_coefficients_zero']
    source=Path(interface['source']);raw=source.read_text();lines=raw.splitlines();assert hashlib.sha256(source.read_bytes()).hexdigest()==interface['source_sha256']
    start,stop=interface['source_interval'];current={};incoming=[];removed=[];outcomes={};seen=[]
    for i,line in enumerate(lines):
        p=line.split();op=p[0]
        if op=='HMR':
            current[p[2]]=i
            if start<=i<stop:outcomes[i]=dict(bit=p[2],quantum=p[1],later_uses=[])
            continue
        bits=re.findall(r'\bb\d+\b',line)
        for bit in bits:
            origin=current.get(bit,-1)
            if start<=i<stop and origin<start:incoming.append((i,line,origin))
            if i>=stop and start<=origin<stop:
                assert op in('Z','CZ','NEG'),('Non-phase external outcome use',i,line)
                assert p[-2:]==['if',bit],('Unexpected conditional shape',i,line)
                outcomes[origin]['later_uses'].append(i);removed.append(i)
    assert not incoming,('Old component consumes external random outcomes',incoming[:5])
    maxbit=max(map(int,re.findall(r'\bb(\d+)\b',raw)),default=0)
    block=a.component.with_suffix('.block.kmx').read_text().splitlines();oldbits=sorted(set(re.findall(r'\bb\d+\b','\n'.join(block))))
    rename={bit:f'b{maxbit+101+j}'for j,bit in enumerate(oldbits)}
    block=[re.sub(r'\bb\d+\b',lambda m:rename[m.group()],line)for line in block]
    discard=set(removed);result=lines[:start]+block+[line for i,line in enumerate(lines[stop:],stop)if i not in discard]
    assert [line for line in result if line.startswith('Z_POW ')]==[line for line in lines if line.startswith('Z_POW ')]
    text='\n'.join(result)+'\n';c=km.Circuit(text);old=km.Circuit(raw);st=c.operation_statistics();so=old.operation_statistics()
    a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    report=dict(status='EXACT_FRONTIER_COMPOSED_GLOBAL_PHASE_AUDIT_PENDING',official_verifier=False,source=str(source),source_sha256=interface['source_sha256'],component=str(a.component),component_proof=str(a.component.with_suffix('.json')),all_legal_input_interface_audit=str(a.interface),source_interval=[start,stop],replacement_interval=[start,start+len(block)],old_static_toffolis=so.num_toffoli_like,new_static_toffolis=st.num_toffoli_like,Toffoli_delta=st.num_toffoli_like-so.num_toffoli_like,Q=c.num_qubits,T=st.num_t_like,rotations=st.num_z_pow(min_clifford_hierarchy_level=4),all_fine_angles_unchanged=True,old_incoming_random_outcomes=[],removed_external_phase_gates=sorted(discard),old_outcomes=[v for v in outcomes.values()if v['later_uses']],fresh_measurement_renaming=rename,output_sha256=hashlib.sha256(text.encode()).hexdigest(),limitation='New component is fully phase-clean on256address states; external uses of its old random outcomes were only Clifford phases and removed. Whole-circuit phase-ledger proof and unchanged official verification remain to be run.')
    a.output.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in('old_outcomes','removed_external_phase_gates','fresh_measurement_renaming')},flush=True)

if __name__=='__main__':main()
