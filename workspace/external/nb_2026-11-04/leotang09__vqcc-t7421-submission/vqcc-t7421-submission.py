# Sources, credits and licenses of the circuits this notebook submits:
# - invsqrt: SomeJoint's split-carry inverse on syed3000's 62-qubit circuit with two of our own dirty-wire window merges. (author T7421 own rewrite over Agniv Banerjee's (SomeJoint) split-carry inverse on Syed Asad Ali's (syed3000) circuit; identity family credited to Kirill Tymchishin and Ehan Mallick; derived from SomeJoint's invsqrt 3827b5f0 (import, 2026-11-03 21:xxZ) by our own rewrite inv/r15/win2.py: the same two split dirty-wire windows as in candidate 2124 (lines 21513/21531 and 25534/25552) merged with one Toffoli fewer each (identity checked by exhaustive 7-wire simulation; identity family after Kirill Tymchishin / Ehan Mallick, none of their code used) version parent = import of 3827b5f0 (graded 2026-11-04T00:00Z); win2.py r15-19; https://www.kaggle.com/code/somejoint/quantum-circuits-24-50-local-gm-split-carries; license Apache-2.0 (parent lineage; see topic 754677 for the pending host ruling)); used for invsqrt (candidate 2131, from import 2131)
# - invsqrt: Agniv Banerjee's (SomeJoint) split-carry inverse on Syed Asad Ali's 62-qubit circuit. Imported unmodified. (author Agniv Banerjee (SomeJoint): split-carry normalisation; Syed Asad Ali (syed3000): base 62-qubit circuit; lineage mrmeows, busyaprime, yoyobar, Ahmed Berat Ozer, Ehan Mallick, Kirill Tymchishin; kaggle:somejoint/quantum-circuits-24-50-local-gm-split-carries (run 2026-11-03T21:xxZ; dataset somejoint/qcc-ladder-parts 21:49Z): output submission.zip -> invsqrt.kmb sha256 3827b5f0 (477,658 B), Agniv Banerjee's new split-carry inverse on Syed Asad Ali's 62-qubit circuit (summary.json: 98,309.13); also packaged by manwithacat's blend 22:xxZ and isabe11am00re 22:xxZ version notebook run 2026-11-03 21:xxZ, pulled 23:55Z; sha256 3827b5f0; https://www.kaggle.com/code/somejoint/quantum-circuits-24-50-local-gm-split-carries; license Apache-2.0 (SomeJoint notebook/dataset and syed3000 notebook/dataset apache-2.0; see topic 754677 for the pending host ruling)); used for invsqrt (candidate 2131, from import 2130)
# - Contains the HW-01 dqi circuit from the Kaggle dataset manwithacat/vqcc-hedge-wizardry (Apache-2.0) by manwithacat (James Barlow): release-and-recompute (HMR, Quantum Voodoo line) on yoyobar's DQI 73e1b187b288 (qcc-local-sota-20261031, SomeJoint / Agniv Banerjee decoder line); 889 -> 888 qubits. (author manwithacat (James Barlow), base circuit by yoyobar; kaggle:manwithacat/vqcc-hedge-wizardry:circuits/dqi/5faba4591853.kmb version dataset lastUpdated 2026-10-30T22:29:11Z (entry HW-01); https://www.kaggle.com/datasets/manwithacat/vqcc-hedge-wizardry; license Apache-2.0); used for dqi (candidate 1673, from import 1673)
# - Chemistry: syed3000's (9,143,39) table with syed3000's loaders 0-3, SomeJoint's window-merged loaders 4-14 and isabe11am00re's weights; assembled by heliosli. Imported unmodified. (author Agniv Banerjee (SomeJoint): loaders 4-14 (window merges on his compiler's output); Syed Asad Ali (syed3000): (9,143,39) table, words, loaders 0-3; isabe11am00re: table weights; Lera (marculera) DF-THC pipeline lineage; assembled by heliosli; kaggle:heliosli/the-dataset-is-public-now-enjoy (run 2026-11-04T02:03Z; dataset heliosli/qcc-circuits-live 02:02Z): output submission.zip -> dfthcsos/: loaders 0-3 as candidate 2117 (syed3000, 308 T) + NEW loaders 4-14 from Agniv Banerjee / SomeJoint's 'Window Merges' release (dataset somejoint/qcc-ladder-parts 2026-11-04T01:00Z, angle_k_4 sha256 48d833b9) + submission.npz 65ec5b26 (isabe11am00re's refit weights, = candidate 2129's npz); same angle_words/tree_edges as 2117 version notebook run 2026-11-04T02:03Z, pulled 02:52Z; angle_k_4 48d833b9, npz 65ec5b26; https://www.kaggle.com/code/heliosli/the-dataset-is-public-now-enjoy; license Apache-2.0 (SomeJoint, syed3000, isabe11am00re and heliosli notebooks/datasets apache-2.0; see topic 754677 for the pending host ruling)); used for dfthcsos (candidate 2132, from import 2132)
# Apache License 2.0: https://www.apache.org/licenses/LICENSE-2.0 (files used unchanged).
# Dataset license: apache-2.0.

"""T7421: the submission for Kaggle google-verifiable-quantum-circuit-compilation.

Every circuit file was graded by the competition's own kickmix verifier on our fleet before it was put in the
attached dataset; this notebook checks each file's sha256 against the manifest and writes them, unchanged, as
/kaggle/working/submission.zip (invsqrt.kmb, dqi.kmb, dfthcsos/angle_k_*.kmb, dfthcsos/submission.npz).
"""
import hashlib
import json
import os
import zipfile


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


root = next((r for r, _, files in os.walk('/kaggle/input') if 'vqcc_manifest.json' in files), None)
assert root, 'vqcc_manifest.json not found under /kaggle/input'
with open(os.path.join(root, 'vqcc_manifest.json')) as f:
    manifest = json.load(f)
out = '/kaggle/working/submission.zip'
with zipfile.ZipFile(out, 'w', compression=zipfile.ZIP_DEFLATED, allowZip64=True) as z:
    for member, m in sorted(manifest['members'].items()):
        path = os.path.join(root, m['file'])
        got = sha256(path)
        assert got == m['sha256'], f'{member}: sha256 {got} != manifest {m["sha256"]}'
        z.write(path, member)
        print(member, got)
print(json.dumps({'submission': out, 'sha256': sha256(out), 'candidate_ids': manifest['candidate_ids']}))
