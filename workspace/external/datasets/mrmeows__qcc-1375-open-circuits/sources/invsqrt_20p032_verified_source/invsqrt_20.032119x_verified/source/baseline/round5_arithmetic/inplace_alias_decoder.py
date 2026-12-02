#!/usr/bin/env python3
"""Fit an exact in-place decoder in a wire that is about to be HMR-erased.

This targeted probe never stores full-domain arrays.  Complete-domain Python
integer bitsets certify every accepted relation and the deferred HMR repair.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import itertools
import json
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / d) for d in ("radical_phase", "qubit", "round4_root")]
import address_quadratic as A
from address_probe import states_at, N
from implicit_curvature import parity_product_gates

START, STOP = 9157, 9635
OLD, TARGET, BIT = 31, 49, 338
FULL = (1 << N) - 1


def qs(line):
    return list(map(int, re.findall(r"\bq(\d+)\b", line)))


def parity(state, wires):
    value = 0
    for q in wires:
        value ^= FULL if q == -1 else state[q]
    return value


def run_block(state, lines):
    q = state[:]
    for line in lines:
        op = line.split()[0]
        w = qs(line)
        assert " if " not in line
        if op == "R":
            assert q[w[0]] == 0
        elif op == "X":
            q[w[0]] ^= FULL
        elif op == "CX":
            q[w[1]] ^= q[w[0]]
        elif op == "CCX":
            q[w[2]] ^= q[w[0]] & q[w[1]]
        else:
            raise AssertionError(line)
    return q


def decoder_gates(cert):
    out = []
    for left, right in cert["products"]:
        out += parity_product_gates(OLD, left, right, [])
    if cert["constant"]:
        out.append(f"X q{OLD}")
    out += [f"CX q{q} q{OLD}" for q in cert["linear"]]
    return out


def apply_frozen_certificate(lines, cert):
    """Deterministically apply a proved certificate to its exact source."""
    text = "\n".join(lines) + "\n"
    assert hashlib.sha256(text.encode()).hexdigest() == cert["source_sha256"]
    start, stop = cert["start"], cert["stop"]
    old, target = cert["in_place_target"], cert["original_target"]
    bit = cert["removed_classical_bit"]
    assert cert["proof"]["status"] == "PASS"
    assert lines[stop] == f"HMR q{old} b{bit}"
    fix_index = cert["proof"]["removed_repair"]["line"]
    assert lines[fix_index] == cert["proof"]["removed_repair"]["text"]
    new = decoder_gates(cert)
    assert new == cert["gates"]
    def rename(match):
        q = int(match[1])
        return "q" + str(target if q == old else old if q == target else q)
    suffix = [re.sub(r"\bq(\d+)\b", rename, line)
              for i, line in enumerate(lines[stop + 1:], stop + 1) if i != fix_index]
    result = lines[:start] + new + suffix
    assert not any(re.search(rf"\bb{bit}\b", line) for line in result)
    return result


def fit(before, after, variables, output, seconds):
    n = len(variables)
    basis = {}
    A.add(basis, FULL, 1 << n)
    for i, q in enumerate(variables):
        A.add(basis, before[q], 1 << i)
    assert len(basis) == n + 1
    pairs = list(itertools.combinations(range(n), 2))
    qb, kernels = {}, []
    for k, (i, j) in enumerate(pairs):
        value, _ = A.reduce(basis, before[variables[i]] & before[variables[j]])
        value, comb = A.add(qb, value, 1 << k)
        if not value:
            kernels.append(A.matrix(comb, pairs, n))
    target = after[TARGET] ^ before[OLD]
    rem, _ = A.reduce(basis, target)
    rem, pm = A.reduce(qb, rem)
    meta = dict(variables=variables, affine_rank=len(basis), quadratic_rank=len(qb),
                quadratic_nullity=len(kernels), in_quadratic_span=not bool(rem))
    print("SPAN", json.dumps(meta), flush=True)
    if rem:
        meta["residual_nonzero_inputs"] = rem.bit_count()
        return None, meta
    rows = A.matrix(pm, pairs, n)
    initial_rank = A.rank(rows)
    meta["initial_rank"] = initial_rank
    print("INITIAL_PRODUCTS", initial_rank // 2, flush=True)
    # The full-domain vectors have served their purpose. The rank walk uses
    # only small matrices in the exact nullspace coset.
    del qb
    attempts = 0
    if kernels and initial_rank > 2 and seconds > 0:
        assert n <= 64, "The frozen C++ rank walker uses uint64_t rows."
        problem = output.with_suffix(".minrank.txt")
        solution = output.with_suffix(".minrank.result")
        problem.write_text(f"{n} {len(kernels)} 1\n" +
                           "\n".join(" ".join(map(str, row)) for row in kernels + [rows]) + "\n")
        subprocess.run([str(ROOT / "round4_root/minrank"), str(problem), str(solution),
                        str(seconds), "50263149"], check=True)
        lines = solution.read_text().splitlines()
        nn, nt, attempts = map(int, lines[0].split())
        assert (nn, nt) == (n, 1)
        rank, *rows = map(int, lines[1].split())
        assert rank == A.rank(rows)
        pm = sum(((rows[i] >> j) & 1) << k for k, (i, j) in enumerate(pairs))
    products, diag = A.factor(pm, pairs, n)
    value = target
    for k, (i, j) in enumerate(pairs):
        if pm >> k & 1:
            value ^= before[variables[i]] & before[variables[j]]
    rem, linear = A.reduce(basis, value)
    assert not rem
    linear ^= diag
    names = lambda mask: [q for i, q in enumerate(variables) if mask >> i & 1]
    cert = dict(products=[[names(left), names(right)] for left, right in products],
                linear=names(linear), constant=bool(linear >> n & 1),
                toffolis=len(products), variables=variables,
                rank=A.rank(rows), rank_search_attempts=attempts,
                rank_search_seconds=seconds)
    actual = FULL if cert["constant"] else 0
    actual ^= parity(before, cert["linear"])
    for left, right in cert["products"]:
        actual ^= parity(before, left) & parity(before, right)
    assert actual == target
    return cert, meta


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, default=ROOT / "round5_memory/both_late66.raw.kmx.gz")
    ap.add_argument("--output", type=Path, default=ROOT / "round5_arithmetic/inplace31_decoder.json")
    ap.add_argument("--seconds", type=float, default=20)
    ap.add_argument("--restored-workspaces", action="store_true")
    ap.add_argument("--max-products", type=int, default=8)
    ap.add_argument("--emit", type=Path)
    args = ap.parse_args()
    source = gzip.open(args.input, "rt").read() if args.input.suffix == ".gz" else args.input.read_text()
    lines = source.splitlines()
    assert not any(l.startswith("SWAP ") for l in lines[:STOP + 1])
    assert lines[START] == "CX q16 q15" and lines[STOP] == f"HMR q{OLD} b{BIT}"
    assert lines[STOP - 1] == f"CX q{OLD} q{TARGET}"
    writes = set()
    for line in lines[START:STOP]:
        op = line.split()[0]
        assert op in ("X", "CX", "CCX", "R"), line
        writes.add(qs(line)[-1])
    assert OLD not in writes
    before = states_at(lines, START)
    after = run_block(before, lines[START:STOP])
    assert before[TARGET] == 0
    assert all(after[q] == before[q] for q in range(len(before)) if q != TARGET)
    print("PURE_BLOCK", dict(start=START, stop=STOP, written=sorted(writes),
                              all_other_wires_restored=True, verified_inputs=N), flush=True)
    excluded = {OLD, TARGET} if args.restored_workspaces else writes | {OLD, TARGET}
    variables = []
    basis = {}
    A.add(basis, FULL, 0)
    for q in range(len(before)):
        if q in excluded:
            continue
        rem, _ = A.add(basis, before[q], 0)
        if rem:
            variables.append(q)
    cert, meta = fit(before, after, variables, args.output, args.seconds)
    report = dict(source_sha256=hashlib.sha256(source.encode()).hexdigest(),
                  start=START, stop=STOP, original_target=TARGET, in_place_target=OLD,
                  old_toffolis=sum(l.startswith("CCX ") for l in lines[START:STOP]),
                  control_mode="restored_workspaces" if args.restored_workspaces else "stationary_wires",
                  full_domain_inputs=N, **meta)
    if cert is None or cert["toffolis"] > args.max_products:
        report.update(status="NO_ECONOMICAL_CERTIFICATE", best_found=cert)
        args.output.with_suffix(".probe.json").write_text(json.dumps(report, indent=2) + "\n")
        print("RESULT", json.dumps({k:v for k,v in report.items()if k not in ("best_found", "variables")}), flush=True)
        return
    new = decoder_gates(cert)
    actual = run_block(before, new)
    expected = after[:]
    expected[OLD], expected[TARGET] = after[TARGET], 0
    assert actual == expected
    uses = [(i,l) for i,l in enumerate(lines) if re.search(rf"\bb{BIT}\b", l)]
    assert len(uses) == 2 and uses[0] == (STOP, lines[STOP]), uses
    fix_index, fix = uses[1]
    assert fix.startswith("Z ") and fix.endswith(f" if b{BIT}")
    assert not any(l.startswith("SWAP ") for l in lines[:fix_index])
    fix_q = qs(fix)[0]
    restore = states_at(lines, fix_index)
    assert restore[fix_q] == before[OLD], "Deferred HMR phase is not the erased original function"
    proof = dict(status="PASS", pure_block=True, all_other_wires_restored=True,
                 in_place_gate_simulation_equal=True, no_new_measurements=True,
                 removed_hmr=dict(line=STOP, qubit=OLD, bit=BIT),
                 removed_repair=dict(line=fix_index, qubit=fix_q, text=fix),
                 deferred_repair_function_equals_original_erased_function=True,
                 full_domain_inputs=N,
                 phase_reason="The removed HMR contributes (-1)^(m*old_q31); its sole deferred Z repair contributes the identical sign for every legal input. Both cancel for each independent random outcome m. All remaining operations follow a q31/q49 permutation.")
    cert.update(report, status="ECONOMICAL_CERTIFICATE", proof=proof,
                gates=new, future_role_swap=[OLD,TARGET],
                removed_classical_bit=BIT,
                no_constant_bit_instruction_needed="The erased bit has one reader; deleting both the HMR and its canceled repair removes all uses.")
    args.output.write_text(json.dumps(cert, indent=2) + "\n")
    args.output.with_suffix(".proof.json").write_text(json.dumps(proof, indent=2) + "\n")
    if args.emit:
        output=apply_frozen_certificate(lines, cert)
        args.emit.write_text("\n".join(output)+"\n")
    print("RESULT", json.dumps(dict(toffolis=cert["toffolis"], old_toffolis=report["old_toffolis"], certificate=str(args.output), proof=proof)), flush=True)


if __name__ == "__main__":
    main()
