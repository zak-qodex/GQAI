"""dqi-source traced build of the ahoirg/SomeJoint generator (our copy).
Usage: build_trace.py BUNDLE WORKDIR OUT.kmb [--guard N] [--thr N] [--patch PATCH.py]
--guard rewrites the ceiling guard in our extracted transform.py (public value 893).
--thr records the source stacks of every qubit allocation that leaves >= thr qubits allocated.
--patch: a python file with apply(work) that edits our extracted copy before import.
"""
from __future__ import annotations
import argparse, collections, hashlib, importlib.util, json, os, resource, sys, time, traceback
from pathlib import Path, PurePosixPath

def sha(p):
    with Path(p).open('rb') as s:
        return hashlib.file_digest(s, 'sha256').hexdigest()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bundle', type=Path); ap.add_argument('work', type=Path); ap.add_argument('out', type=Path)
    ap.add_argument('--guard', type=int); ap.add_argument('--thr', type=int, default=10**9)
    ap.add_argument('--patch', type=Path, action='append', default=[])
    ap.add_argument('--markstack', default=None)
    ap.add_argument('--nokmb', action='store_true')
    a = ap.parse_args()
    work, out = a.work.resolve(), a.out.resolve()
    os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    import kickmix as km
    t0 = time.perf_counter()
    bundle = json.loads(a.bundle.read_text(encoding='utf-8'))
    work.mkdir(parents=True, exist_ok=False)
    for name, pin in bundle['files'].items():
        rel = PurePosixPath(name)
        assert not rel.is_absolute() and '..' not in rel.parts and ':' not in name and chr(92) not in name
        data = pin['text'].encode('utf-8')
        assert hashlib.sha256(data).hexdigest() == pin['sha256']
        (work / name).parent.mkdir(parents=True, exist_ok=True)
        (work / name).write_bytes(data)
    if a.guard is not None:
        tp = work / 'portable_builder/transform.py'
        t = tp.read_text(); old = 'homogeneous_start, carry_start, guard = 6, 7, 893'
        assert t.count(old) == 1; tp.write_text(t.replace(old, old[:-3] + str(a.guard)))
    for p in a.patch:
        spec = importlib.util.spec_from_file_location('patch_' + p.stem, p)
        m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); m.apply(work)
    changed = sorted(n for n, pin in bundle['files'].items() if sha(work / n) != pin['sha256'])
    source = work / 'blocks/dqi/pro-q18-900/source'; helpers = work / 'portable_builder'
    sys.path.insert(0, str(helpers)); sys.modules['circ'] = km
    spec = importlib.util.spec_from_file_location('carry_decoder', source / 'decode_best.py')
    module = importlib.util.module_from_spec(spec); sys.modules[spec.name] = module; spec.loader.exec_module(module)
    sys.path.insert(0, str(helpers))
    from transform import install
    manager, tr = install(module.decode, source)
    (out.parent).mkdir(parents=True, exist_ok=True)
    (out.parent / (out.stem + '.carry.diff')).write_text(tr.pop('source_diff'))
    sites = collections.Counter(); hist = collections.Counter(); root = str(work)
    livemap = {}; peakdump = {}; fncount = collections.Counter(); seq = []; labels = {}
    lastkey = [None]
    def _count(self, args=()):
        if a.markstack == 'FNTAG':
            f = sys._getframe(2); fr = []
            while f is not None and len(fr) < 4:
                fn = f.f_code.co_filename
                if fn.startswith(root) or fn.startswith('<'): fr.append(f.f_code.co_name)
                f = f.f_back
            key = stage[0] + '|' + '<'.join(fr)
            if key != lastkey[0]:
                lastkey[0] = key; km.CircuitBuilder.info_tag(self, 'fn|' + key)
            return
        if a.markstack == 'FNCOUNT':
            if any(str(x).startswith('b') for x in args): return
            f = sys._getframe(2); fr = []
            while f is not None and len(fr) < 4:
                fn = f.f_code.co_filename
                if fn.startswith(root) or fn.startswith('<'): fr.append(f.f_code.co_name)
                f = f.f_back
            key = stage[0] + '|' + '<'.join(fr); fncount[(stage[0], '<'.join(fr), self.num_allocated_qubits)] += 1; seq.append(labels.setdefault(key, len(labels)))
    STAGES = {'extract', 'synthesis', 'convert', 'scan', 'unconvert', 'unsynthesis', 'unextract'}
    stage = ['(pre)']; stagemax = {}; markmax = collections.defaultdict(int)
    class TB(km.CircuitBuilder):
        def free(self, x, *rest):
            try:
                for q in (x if hasattr(x, '__len__') else [x]): livemap.pop(str(q), None)
            except TypeError:
                livemap.pop(str(x), None)
            return super().free(x, *rest)
        def alloc_qubits(self, n):
            r = super().alloc_qubits(n)
            k = self.num_allocated_qubits
            if a.thr < 10**9:
                site = ' < '.join(f'{Path(f.filename).name}:{f.name}:{f.lineno}' for f in reversed(traceback.extract_stack()[-5:-1])
                                  if f.filename.startswith(root) or f.filename.startswith('<'))
                for q in r: livemap[str(q)] = site
                if k >= a.thr + 1 and (k, site) not in peakdump:
                    peakdump[(k, site)] = sorted(collections.Counter(livemap.values()).items(), key=lambda t: -t[1])
            hist[k] += 1
            if a.markstack == 'STAGEMAX':
                stagemax[stage[0]] = max(stagemax.get(stage[0], 0), k)
                fr = [f.name for f in traceback.extract_stack()[:-1] if f.filename.startswith(root) or f.filename.startswith('<')]
                markmax[(stage[0], '<'.join(fr[-1:-4:-1]))] = max(markmax[(stage[0], '<'.join(fr[-1:-4:-1]))], k)
            if k >= a.thr:
                fr = [f'{Path(f.filename).name}:{f.name}:{f.lineno}' for f in traceback.extract_stack()[:-1]
                      if f.filename.startswith(root)]
                sites[(k, n, ' < '.join(reversed(fr[-7:])))] += 1
            return r
        def ccx(self, *x, **k):
            _count(self, x); return super().ccx(*x, **k)
        def ccz(self, *x, **k):
            _count(self, x); return super().ccz(*x, **k)
        def cswap(self, *x, **k):
            n = 1
            try: n = len(x[1])
            except TypeError: pass
            for _ in range(n): _count(self, x[:1])
            return super().cswap(*x, **k)
        def init_and(self, *x, **k):
            _count(self, x); return super().init_and(*x, **k)
        def mark(self, name, *x, **k):
            if name in STAGES: stage[0] = name
            if a.markstack == 'STAGEMAX':
                stagemax[stage[0]] = max(stagemax.get(stage[0], 0), self.num_allocated_qubits)
            if a.markstack and name == a.markstack:
                fr = [f'{Path(f.filename).name}:{f.name}:{f.lineno}' for f in traceback.extract_stack()[:-1]
                      if f.filename.startswith(root)]
                marks[f'alloc={self.num_allocated_qubits} ' + ' < '.join(reversed(fr[-9:]))] += 1
            return super().mark(name, *x, **k)
    marks = collections.Counter()
    b = TB()
    syn = [b.alloc_qubits(12) for _ in range(70)]
    masks = [b.alloc_bits(12) for _ in range(4095)]
    module.decode(b, syn, masks)
    meta = []
    for i in range(70):
        meta.append(f'REGISTER r{i} "S{i}"'); meta.extend(f'APPEND_TO_REGISTER q{12*i+k} r{i}' for k in range(12))
    for j in range(4095):
        meta.append(f'REGISTER r{70+j} "E{j}"'); meta.extend(f'APPEND_TO_REGISTER b{12*j+k} r{70+j}' for k in range(12))
    c = km.Circuit('\n'.join(meta)) + b.finish_circuit()
    if not a.nokmb: c.to_file(str(out), format='kmb')
    rec = dict(output=str(out), sha256=None if a.nokmb else sha(out), guard=a.guard, patches=[str(p) for p in a.patch], changed_files=changed,
               Q=c.num_qubits, ops=len(c), static_toffoli=c.operation_statistics().num_toffoli_like,
               bank=manager.receipt()['start_group'], seconds=time.perf_counter() - t0,
               peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
               alloc_hist_top={k: hist[k] for k in sorted(hist)[-6:]},
               stage_max_alloc=stagemax,
               fn_counts=[dict(stage=s, fn=f, alloc=al, n=v) for (s, f, al), v in fncount.items()],
               fn_max_alloc=sorted([dict(stage=s, fn=f, max=v) for (s, f), v in markmax.items()], key=lambda d: -d['max'])[:80],
               live_at_peak=[dict(alloc=k, trigger=s, live=v) for (k, s), v in peakdump.items()],
               mark_sites=[dict(count=v, stack=s) for s, v in marks.most_common(40)],
               peak_sites=[dict(alloc=k, n=n, count=v, stack=s) for (k, n, s), v in sites.most_common(60)])
    (out.parent / (out.stem + '.receipt.json')).write_text(json.dumps(rec, indent=1, default=str) + chr(10))
    if seq: (out.parent / (out.stem + '.fnseq.json')).write_text(json.dumps(dict(labels=sorted(labels, key=labels.get), seq=seq)))
    print(json.dumps({k: rec[k] for k in ('sha256', 'Q', 'ops', 'static_toffoli', 'seconds', 'peak_rss_mib', 'alloc_hist_top')}, default=str), flush=True)

if __name__ == '__main__':
    main()
