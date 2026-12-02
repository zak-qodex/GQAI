"""Portable deterministic rebuild API for the frozen bridge-family certificates.

The caller configures and hash-checks the official runtime before importing
this module. Compiler dependencies are ordinary sibling modules: rank_parity,
streamed_native, overlap_native, audit_affine_hmr and native_checks. No research
workspace paths or numerical optimization are required.
"""
from pathlib import Path
import hashlib
import json
import shutil
import numpy as np
import kickmix as km
import rank_parity as core
from streamed_native import build_streamed
from overlap_native import build_overlap
from audit_affine_hmr import audit
from native_checks import check


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rebuild_component(words, batch, certificate):
    """Return (exact circuit, requested XOR table, native resource counts)."""
    delta=core.delta_batch(words,4,int(batch))
    ac=core.coefficients(delta,8,4)
    if certificate['invalid_address_ANF_zeroed']:
        for h in range(ac.shape[0]):
            for l in range(ac.shape[1]):
                if ((h<<4)|l)>=len(words):ac[h,l]=0
    method=certificate['method']
    if method.startswith('JOINT_STAGE_BRIDGE'):
        circuit,stats=build_overlap(delta,ac,certificate['stage_terms'])
    elif method=='INDEPENDENT_STAGE_32_12_FALLBACK':
        circuit,stats=build_streamed(delta,ac,certificate['stage_terms'])
    else:
        raise ValueError(f'Unknown certificate method: {method}')
    return circuit,delta,stats


def rebuild_family(source_family, output, native_shots=1):
    """Rebuild and prove all saved bytes; return a component-only report.

    source_family contains dfthcsos/submission.npz, certificates/plan_k.json,
    and family_report.json. output must not exist. A caller may subsequently
    run unchanged dfthcsos.verify on output/dfthcsos for the chemistry result.
    """
    source_family=Path(source_family);output=Path(output)
    output.mkdir(parents=True,exist_ok=False)
    expected=json.loads((source_family/'family_report.json').read_text())
    source_npz=source_family/'dfthcsos/submission.npz'
    assert sha(source_npz)==expected['source_npz_sha256']
    with np.load(source_npz,allow_pickle=False) as z:
        words=z['angle_words'].copy()
        assert int(z['brot'])==8
    destination=output/'dfthcsos';destination.mkdir()
    shutil.copyfile(source_npz,destination/'submission.npz')
    verification=output/'verification';verification.mkdir()
    rows=[]
    for item in expected['components']:
        k=item['batch']
        certificate=json.loads((source_family/'certificates'/f'plan_{k}.json').read_text())
        circuit,delta,stats=rebuild_component(words,k,certificate)
        path=destination/f'angle_k_{k}.kmb';circuit.to_file(path,format='kmb')
        assert sha(path)==item['sha256'],('nonidentical circuit bytes',k)
        saved=km.Circuit.from_file(path,format='kmb')
        proof=audit(str(saved),delta,saved.num_qubits)
        assert proof['CCX']==stats['T']==item['T'] and saved.num_qubits==item['Q']
        if native_shots:
            native=check(saved,delta,brot=8,repeats=native_shots,seed=918732+k)
            assert native==stats['T']
        row={'batch':k,'T':stats['T'],'Q':int(saved.num_qubits),'sha256':sha(path),
             'byte_identical':True,'proof':proof,'native_targets_per_address':native_shots}
        rows.append(row)
        (verification/f'batch_{k}.json').write_text(json.dumps(row,indent=2)+'\n')
    assert sha(destination/'submission.npz')==expected['source_npz_sha256']
    result={'status':'BYTE_IDENTICAL_EXACT_LOOKUP_REBUILD_NOT_A_CHEMISTRY_SCORE',
            'num_circuits':len(rows),'T_per_pass':sum(x['T'] for x in rows),
            'max_circuit_Q':max(x['Q'] for x in rows),
            'source_npz_sha256':expected['source_npz_sha256'],'NPZ_byte_identical':True,
            'all_circuit_bytes_identical':True,'all_saved_byte_proofs_passed':True,
            'native_targets_per_address':native_shots,'full_chemistry_verify_run':False,
            'components':rows}
    (output/'reproduction_report.json').write_text(json.dumps(result,indent=2)+'\n')
    return result
