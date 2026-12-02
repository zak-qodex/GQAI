"""dqi-source runner: copy of ahoirg's build_dqi.py (Apache-2.0, SomeJoint source, yoyobar carry), from
work/dqi-source/gen/build_dqi.py. Changes: no psutil (not installed; peak memory via resource), the
sha/size checks are reported instead of asserted so the output is kept for inspection, optional --out.
Usage: build_gen.py BUNDLE WORKDIR [OUT.kmb]
"""
from __future__ import annotations
import hashlib, importlib.util, json, os, resource, sys, time
from pathlib import Path, PurePosixPath

def sha(path):
    with Path(path).open('rb') as s:
        return hashlib.file_digest(s, 'sha256').hexdigest()

def main():
    bundle_path, work = Path(sys.argv[1]), Path(sys.argv[2]).resolve()
    out = Path(sys.argv[3]).resolve() if len(sys.argv) > 3 else work / 'dqi.kmb'
    os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    import kickmix as km
    started = time.perf_counter()
    bundle = json.loads(bundle_path.read_text(encoding='utf-8'))
    assert bundle['schema'] == 1 and bundle['candidate'] == 'hybrid6-guard893'
    assert len(bundle['files']) == 248
    work.mkdir(parents=True, exist_ok=False)
    for name, pin in bundle['files'].items():
        rel = PurePosixPath(name)
        assert not rel.is_absolute() and '..' not in rel.parts and ':' not in name and chr(92) not in name
        target = work / name
        assert target.resolve().is_relative_to(work)
        data = pin['text'].encode('utf-8')
        assert len(data) == pin['bytes'] and hashlib.sha256(data).hexdigest() == pin['sha256']
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open('xb') as s:
            s.write(data)
    source = work / 'blocks/dqi/pro-q18-900/source'
    helpers = work / 'portable_builder'
    sys.path.insert(0, str(helpers))
    sys.modules['circ'] = km
    spec = importlib.util.spec_from_file_location('carry_decoder', source / 'decode_best.py')
    module = importlib.util.module_from_spec(spec); sys.modules[spec.name] = module; spec.loader.exec_module(module)
    sys.path.insert(0, str(helpers))
    from transform import install
    import carry_hybrid, transform, source_utils
    for h in (carry_hybrid, transform, source_utils):
        assert Path(h.__file__).resolve().parent == helpers
    manager, transformation = install(module.decode, source)
    (work / 'carry-source.diff').write_text(transformation.pop('source_diff'), encoding='utf-8')
    print(json.dumps(dict(stage='imported', seconds=time.perf_counter() - started)), flush=True)
    b = km.CircuitBuilder()
    syndromes = [b.alloc_qubits(12) for _ in range(70)]
    masks = [b.alloc_bits(12) for _ in range(4095)]
    module.decode(b, syndromes, masks)
    bank = manager.receipt()
    meta = []
    for i in range(70):
        meta.append(f'REGISTER r{i} "S{i}"'); meta.extend(f'APPEND_TO_REGISTER q{12*i+k} r{i}' for k in range(12))
    for j in range(4095):
        meta.append(f'REGISTER r{70+j} "E{j}"'); meta.extend(f'APPEND_TO_REGISTER b{12*j+k} r{70+j}' for k in range(12))
    c = km.Circuit('\n'.join(meta)) + b.finish_circuit()
    out.parent.mkdir(parents=True, exist_ok=True)
    c.to_file(str(out), format='kmb')
    digest = sha(out)
    unchanged = all(sha(work / n) == p['sha256'] for n, p in bundle['files'].items())
    receipt = dict(output=str(out), output_sha256=digest, expected=bundle['expected_native_sha256'],
                   match=digest == bundle['expected_native_sha256'], Q=c.num_qubits, ops=len(c),
                   ops_expected=63176209, static_toffoli=c.operation_statistics().num_toffoli_like,
                   bank=bank, sources_unchanged_after_build=unchanged, seconds=time.perf_counter() - started,
                   peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    (out.parent / (out.stem + '.receipt.json')).write_text(json.dumps(receipt, indent=2, default=str) + '\n')
    print(json.dumps(receipt, default=str), flush=True)

if __name__ == '__main__':
    main()
