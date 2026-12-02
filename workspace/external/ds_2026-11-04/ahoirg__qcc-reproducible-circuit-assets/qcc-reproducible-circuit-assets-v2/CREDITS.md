## Credits and provenance

This notebook combines an adapted source-built DQI circuit with unchanged
public inverse-square-root and chemistry artifacts. **QCC Reproducible Circuit
Assets** is a new packaging of those identified inputs and the DQI build
sources; it does not claim new authorship of the upstream circuits, trained
factorization, words or arithmetic plans. File hashes identify the exact
artifacts used.

| Author / project | Source | What this notebook uses |
|---|---|---|
| **Google Quantum AI and the competition authors / Qualtran** | [Google Quantum AI — Verifiable Quantum Circuit Compilation](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation), [Qualtran](https://github.com/quantumlib/Qualtran) | Task definitions, competition data and reference integrals, kickmix, the official format checks and unchanged benchmark verifiers. The competition data remain a separate notebook input. |
| **Agniv Banerjee / SomeJoint and the team credited in the source** | [Quantum Circuits — 23.46 Local GM: 900-Qubit DQI, version 23](https://www.kaggle.com/code/somejoint/quantum-circuits-23-46-local-gm-900-qubit-dqi?scriptVersionId=364288111); [QCC DQI 900 Undo, dataset version 1](https://www.kaggle.com/datasets/somejoint/qcc-dqi-900-undo/versions/1) | The q18 decoder, arithmetic and converter source bundle, together with the 26 supporting text/JSON inputs. The upstream source files and their license notices are retained. |
| **yoyobar** | [QCC Local SOTA 20261031, dataset version 1](https://www.kaggle.com/datasets/yoyobar/qcc-local-sota-20261031/versions/1) | The r10 one-carry pole-history idea and conjunction ladder from the published complete patch, adapted here to the q18 lifetime. This is also part of the inverse circuit's inherited lineage. |
| **Ahmed Berat Ozer** | [Quantum AI — DF-THC Group Compression, version 18](https://www.kaggle.com/code/ahmedberatozer/quantum-ai-df-thc-group-compression?scriptVersionId=364306518); [VQCC v18 Portfolio, dataset version 1](https://www.kaggle.com/datasets/ahmedberatozer/vqcc-v18-portfolio/versions/1) | The exact supplied inverse circuit and chemistry factor plus fifteen ANGLE circuits. The chemistry includes Ozer's normalization polish and per-loader seed selection. Those 17 binary/factor assets are reused unchanged. The DQI circuit is built separately from the credited q18 source. |
| **Marculera / Lera** | [DF-THC 10x: compact groups from the Hamiltonian](https://www.kaggle.com/code/marculera/df-thc-10x-compact-groups-from-the-hamiltonian); [DFTHC Compact Pipeline](https://www.kaggle.com/datasets/marculera/dfthc-compact-pipeline) | The underlying `(R,B,C)=(9,143,42)` chemistry table and angle words, compact-group seed, row dealing, augmented-Lagrangian refit and tensorqrom emitter lineage, as incorporated in Ozer's supplied chemistry assets. This notebook does not retrain that factorization. |
| **Ehan Mallick** | [Invsqrt 20.65: two 3-to-2 AND merges on y6225](https://www.kaggle.com/code/ehanmallick/invsqrt-20-65-two-3-to-2-and-merges-on-y6225) | The two AND-count reductions in the selected 62-qubit inverse-square-root circuit, distributed through the Ozer portfolio and reused byte for byte. |
| **yoyobar, Akmal Xodarev / busyaprime, and mrmeows / team selenium** | [yoyobar's 62-qubit invsqrt notebook](https://www.kaggle.com/code/yoyobar/lb-22-99-invsqrt-101-62-qubits); [busyaprime's public circuit release](https://www.kaggle.com/code/busyaprime/lb-22-72431-22x-cheaper-than-google-s-circuits); [QCC open circuits and sources](https://www.kaggle.com/datasets/mrmeows/qcc-1375-open-circuits) | The inherited inverse circuit architecture and arithmetic, including busyaprime's work on the mrmeows/team selenium line, followed by yoyobar's 62-qubit rework and Ozer's patch before Ehan Mallick's merges. |
| **James Barlow / manwithacat** | [kickmix-engine](https://github.com/manwithacat/kickmix-engine) | Rust screening used in the recorded local validation of the selected circuits. This notebook itself runs the unchanged official verifiers. |

**DQI design lineage.** SomeJoint's source credits **Ahmed Berat Ozer** for
the earlier narrowing, **Alex Chilton** for the Schur-decoder implementation
and **jday96314** for its QuantumAI design and classical models; **mrmeows**,
**Ozer** and **manwithacat** for mask projection; and **Dmitrii Gluzdov**,
**Agniv Banerjee / SomeJoint**, **ViberTeam** and **Phuc Thai / DePie** for
earlier decoder and phase-solve work. See the
[upstream source notebook and its attribution section](https://www.kaggle.com/code/somejoint/quantum-circuits-23-46-local-gm-900-qubit-dqi?scriptVersionId=364288111)
and [Alex Chilton's Verified Three-Task Portfolio](https://www.kaggle.com/code/alexchilton/23-26-lb-verified-three-task-portfolio).
The source notebook explicitly credits **GPT-6 Astra Pro**, **Claude**, and
its AI-agent build/review teams directed for Agniv Banerjee for the q18
arithmetic, decoder, implementation and checks. That authorship attribution
is retained here rather than reassigned to this notebook.
The same upstream attribution also names **Rudra Bhaskar**, **Zongao Bian**,
**Mizero Lucky Gall**, **Gu et al.** and **Guang Hao Low** in its wider
inherited lineage. These acknowledgements are retained as upstream lineage,
not as claims that this notebook independently imported each person's code.

**Chemistry design lineage.** The selected C42 assets retain the following
contributions, as attributed by Marculera and Ozer:

- **Ahmed Berat Ozer**: the `D(w)` penalty, progressive rounding, refits and
  earlier factorization datasets; see the linked Group Compression notebook
  and [DF-THC Group Compression Factorization](https://www.kaggle.com/datasets/ahmedberatozer/df-thc-group-compression-factorization).
- **SomeJoint / Agniv Banerjee**: coded low bits and their loader structure;
  [QCC Our Chemistry B143 C60 XOR2](https://www.kaggle.com/datasets/somejoint/qcc-our-chemistry-b143-c60-xor2).
- **mrmeows**: the lookup emitter design and one-body word polish;
  [QCC open circuits and sources](https://www.kaggle.com/datasets/mrmeows/qcc-1375-open-circuits).
- **heliosli** and **Vladislav Lavrentev / lightningv08**: five-word ANGLE
  batching/loaders; [QCC Circuits Live](https://www.kaggle.com/datasets/heliosli/qcc-circuits-live)
  and [Bezout Schur 5-Word QROM](https://www.kaggle.com/code/lightningv08/bezout-schur-5-word-qrom).
- **kozykappa / Kozykorpesh and Sumit Chongder**: banked QROM and the signed
  Givens gauge; **kozykappa and Artem1410 / anazemcev**: copy-column gauge
  and effective-normalization refinement;
  [Quantum AI — Complete-Domain Affine Compilation](https://www.kaggle.com/code/kozykappa/quantum-ai-complete-domain-affine-compilation).
- **haideptry**, through **Phuc Thai / phucthaiv02 (DePie)**: per-group
  orthogonal gauge; **phucthaiv02** also showed refitting after rounding;
  [QCC Verified Portfolio — DF-THC Retraining Study](https://www.kaggle.com/code/phucthaiv02/qcc-verified-portfolio-df-thc-retraining-study).
- **Michael Rustad**: the eight-bit `B >= 129` resource regime and L-BFGS
  refits; [VQCC R10 Merged-Group Chemistry](https://www.kaggle.com/code/michaelrustad/vqcc-r10-merged-group-chemistry-12-87-lb).
  **k256net and Dmitrii Gluzdov**: earlier factorization lineage, as retained
  in [Marculera's Credits and references](https://www.kaggle.com/code/marculera/df-thc-10x-compact-groups-from-the-hamiltonian).

**Further inverse lineage.** The supplied artifact also credits **heliosli**,
**Phuc Thai / DePie**, **Dmitrii Gluzdov** and **marsyas**. Ozer's distribution
and the Ehan/yoyobar/busyaprime sources above retain that chain. The credited
yoyobar release states that its 62-qubit rework used GPT-6 Astra.

**This notebook's contribution — ahoirg.** The DQI wrapper adapts the
one-carry lifetime to the q18 decoder, uses homogeneous groups 6 through 16,
retains P6 explicitly, and carries groups 7 through 16. It also provides
hash-pinned input staging, portable source reproduction, full official
multi-salt verification, run-identity reporting and checked ZIP packaging.
The chemistry and inverse artifacts are not presented as new designs by
ahoirg. The selected DQI circuit is approximate: the official verifier
checks its outputs and error-dependent cost on the declared samples;
finite passing runs are not a universal exactness proof of its domain
assumptions.

**Terms and notices.** Each upstream contribution retains its own terms.
The source bundle includes the supplied Apache License 2.0 text and source
notices; packaging these materials does not relicense all upstream circuits
or data. SomeJoint's attribution notes that the earlier jday96314 repository
states no license; that design-lineage note is retained rather than replaced
with a blanket licensing claim. New wrapper changes are identified separately
from unchanged upstream source and assets. NumPy, SciPy and psutil retain
their respective project licenses.
