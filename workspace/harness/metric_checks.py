"""The Kaggle metric's pre-verification checks, re-implemented for local use.

Source: the public metric notebook `metric/google-quantum-ai-metric` (downloaded to
external/notebooks/metric__google-quantum-ai-metric/), functions read_circuit, read_npz,
find_one and generate_standard_submission. Kaggle rejects a submission that fails any of
these before a verifier runs, so score_submission.py runs them first.
"""

from __future__ import annotations

import math
import stat
import zipfile
from pathlib import Path

import numpy as np

ALLOWED_INSTRUCTIONS = {
    'X', 'CX', 'CCX', 'Z', 'CZ', 'CCZ', 'Z_POW', 'NEG', 'SWAP', 'CSWAP', 'R', 'HMR', 'BIT_INVERT', 'BIT_STORE0',
    'BIT_STORE1', 'PUSH_CONDITION', 'POP_CONDITION', 'INFO_TAG', 'DEBUG_PRINT',
}  # fmt: skip
MAX_QUBIT_OR_BIT_ID = 2**30 // 1536  # 699,050
MAX_NPZ_BYTES = 2**26
ORBITALS = 76
ANGLE_QUBIT_CAP = 128  # dfthcsos verify.QUBIT_CAP, used by the metric as the angle circuits' register cap.
DQI_MAX_REGISTERS = 70 + 4095


def check_file(path: Path, root: Path) -> None:
    st = path.lstat()
    if not stat.S_ISREG(st.st_mode) or st.st_nlink > 1 or not path.resolve().is_relative_to(root.resolve()):
        raise ValueError(f'{path.name} must be a regular file, not a link or a special file')


def check_circuit(path: Path, max_registers: int) -> None:
    import kickmix

    c = kickmix.Circuit.from_file(str(path), format=path.suffix.removeprefix('.'))
    unsupported = set(c.operation_statistics()) - ALLOWED_INSTRUCTIONS
    if unsupported:
        raise ValueError(f'{path.name}: unsupported instructions {sorted(unsupported)}')
    largest = max(c.num_qubits, c.num_bits) - 1
    if largest >= MAX_QUBIT_OR_BIT_ID:
        raise ValueError(f'{path.name}: qubit or bit id {largest} >= {MAX_QUBIT_OR_BIT_ID}')
    if c.num_registers > max_registers:
        raise ValueError(f'{path.name}: {c.num_registers} registers, limit {max_registers}')
    if not all(isinstance(name, str) for name in c.register_data):
        raise ValueError(f'{path.name}: every register needs a name')


def check_npz(path: Path) -> None:
    spec = {
        'U': ('f', ('R', 'B', ORBITALS)),
        'W': ('f', ('R', 'B', 'C')),
        'H2_I': ('f', ('R', 'C')),
        'H1_I': ('f', ()),
        'Hsym_lower': ('f', (ORBITALS * (ORBITALS + 1) // 2,)),
        'tree_edges': ('iu', (ORBITALS - 1, 2)),
    }
    dims: dict[str, int] = {}
    total = 0
    with zipfile.ZipFile(path) as z:
        members = {n.removesuffix('.npy'): n for n in z.namelist()}
        missing = [k for k in spec if k not in members]
        if missing:
            raise ValueError(f'{path.name} has no {missing}')
        for key, (kinds, shape_spec) in spec.items():
            with z.open(members[key]) as m:
                if np.lib.format.read_magic(m) != (1, 0):
                    raise ValueError(f'{key}: not .npy format 1.0')
                shape, _, dtype = np.lib.format.read_array_header_1_0(m)
            if dtype.kind not in kinds or dtype.names is not None or dtype.subdtype is not None or dtype.byteorder == '>':
                raise ValueError(f'{key}: dtype {dtype} is not a plain {kinds!r} type')
            ok = len(shape) == len(shape_spec) and all(
                s > 0 and s == (dims.setdefault(e, s) if isinstance(e, str) else e) for s, e in zip(shape, shape_spec))
            if not ok:
                raise ValueError(f'{key}: shape {shape} does not match {shape_spec} ({dims})')
            total += math.prod(shape) * dtype.itemsize
    if total > MAX_NPZ_BYTES:
        raise ValueError(f'{path.name}: arrays take {total:,} bytes > {MAX_NPZ_BYTES:,}')


def check_submission(root: Path, paths: dict[str, Path]) -> None:
    """Runs every metric pre-check; raises ValueError on the first failure."""
    for name in ('invsqrt', 'dqi'):
        check_file(paths[name], root)
    check_circuit(paths['invsqrt'], 1)
    check_circuit(paths['dqi'], DQI_MAX_REGISTERS)
    d = paths['dfthcsos']
    for f in sorted(d.glob('angle_k_*.km?')):
        check_file(f, root)
        check_circuit(f, ANGLE_QUBIT_CAP)
    check_file(d / 'submission.npz', root)
    check_npz(d / 'submission.npz')
