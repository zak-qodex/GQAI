# Current selection and attribution

The baseline is Syed Asad Ali's public own-circuit portfolio, Kaggle script365469277, observed score24.53786. Its inverse6eea5d21 and all16Chemistry files (NPZ932ea389 plus15loaders) are copied byte for byte. The author credits the public inverse line, SomeJoint's DQI kit/narrow return, Ali Haydar Özdağ's flag carry, Lera's DF-THC pipeline, Ahmed Berat Özer's rounding, Heliosli's weight-refit example and manwithacat's verifier. See UPSTREAM-SYED-OWN-NOTEBOOK-NOTICES.md and upstream dataset metadata for the original public notices. The author reports verification using kickmix-engine; we do not describe that as a new local original-verifier inverse full run.

Its exactDQI member is fc3ba816. We substitute the already-qualified yoyobar06aa8ca2 one-CCZ rewrite, saving exactlyone paid Toffoli-equivalent gate relative to this baseline atQ891. This reuses our existing exact-file original-verifier qualification, rather than claiming a newly discovered rewrite. The previousv23 748b candidate saves twoCCZ againstfc3 and is not selected for this single-gate release.

Original notebook code/prose by yoyobar remainApache2.0; borrowed components retain their own source terms and credited lineage. The mixed dataset usesOther, and the supplied image is excluded from code relicensing. Earlier public releases and historical notices follow; their selections are superseded by CURRENT_RELEASE.md and portfolio-manifest.json.

---

## Historical notices from earlier releases

# Sources and credits

- Invsqrt: Ehan Mallick's 62Q circuit builds on yoyobar and GPT-6 Astra's 62Q work and public contributions from mrmeows / team selenium, busyaprime, Ahmed Berat Özer and manwithacat. https://www.kaggle.com/code/ehanmallick/invsqrt-20-65-two-3-to-2-and-merges-on-y6225
- DQI: an intermediate composition on SomeJoint's public q26 892Q decoder and manwithacat's HW-08 edits, with selected local tensor, lead-product, rare-case and product-caching work. Product caching builds on Busya PRIME's public work. This candidate retains approximate rare branches; see the Notebook for verification scope. https://www.kaggle.com/code/somejoint/quantum-circuits-23-85-local-gm-892-qubit-dqi and https://www.kaggle.com/code/manwithacat/vqcc-hedge-wizardry-notebook
- Chemistry: Heliosli weights on Lera's (9,143,40) factorization and loaders by Lera and Dmitrii Gluzdov, with contributions across the public lineage. https://www.kaggle.com/code/heliosli/the-dataset-is-public-now-enjoy and https://www.kaggle.com/code/marculera/df-thc-10x-compact-groups-from-the-hamiltonian
- Retain all applicable upstream copyright/license/NOTICE terms. DQI's earlier decoder lineage includes https://github.com/jday96314/QuantumAI, for which the inherited notice reports no explicit source license. This release does not assert that downstream labels relicense every ancestor.
- Organizers: Google Quantum AI / Qualtran for task definitions and verifiers.

## Public microstep release
DQI148bc9bc extends the public e392 circuit by two existing product-cache opportunities (gap822 and5504), retaining892Q and all existing rare-branch approximations. Chemistry b934a726 is imported byte for byte from Heliosli's public notebook output of2November. No local Chemistry gauge polish or unpublished invsqrt improvement is applied. Original notices above continue to apply.

## Ahmedv21 public weight update
Chemistry NPZ008cc8 is imported byte for byte from Ahmed Berat Özer's Quantum AI—DF-THC Group Compression v21 (https://www.kaggle.com/code/ahmedberatozer/quantum-ai-df-thc-group-compression). The author describes native augmented-Lagrangian and gauge polishing of Heliosli's public b934. Its15 loaders and all angle_words are unchanged. We retain our public148bc9 DQI and do not use Ahmed's older e392 DQI. Only the selected public portfolio is included. Author's dataset license isOther; all source notices remain.

## C40 weight-only refinement
This release uses our small fixed-word refinement of Heliosli publicc5b5ad C40 weights, retaining the public factorization/angle scaffold and all15loaders. The previous Ahmedv21 import remains part of the documented history; its weights are superseded here. Current invsqrt and DQI retain their exact released bytes. This is a coefficient-only update, independently verified with two salts. All upstream notices and terms above remain.

## Current public C40 and one-paid-gate release
The selected Chemistry files now use Heliosli v42 weights and Hedge Wizardry HW-13 loaders; prior Ahmed/C40-polish entries above are historical. See UPSTREAM-HEDGE-HW13-CREDITS.md for the active compiler/weights lineage. Public invsqrt bce remains unchanged. Our existing public DQI148bc9 receives exactly one further natural product-cache reuse (3f7de9dd): two CSWAP replaced with one CCX plus affine/HMR handling, net one paid Toffoli-equivalent gate saved. No extra rare branches are omitted. This does not claim CCX-count or total-operation reduction. Stronger private research circuits are not selected.

Current public C40 refresh: see UPSTREAM-C40-NEW-LOADERS-CREDITS.md for the selected79044abf weights and newloader revision; earlier entries remain historical attribution.

This release continues Heliosli public C40 weights1a983 and previously credited loaders. Local contributions by yoyobar: the C40 coefficient update2094 and one additional natural DQI paid-gate saving3f7→e01. Upstream authors and notices above remain applicable.

V20 selection supersedes local2094 coefficients with Heliosli latestpublic6a5 coefficients. This coefficient update is credited to the upstream publisher; our onepaidgate DQI e01 remains applied. Earlier local2094 research remains historical work.

Current release selects the exact Kirill/Lonnie confirmed public portfolio, replacing only DQI with yoyobar local one-CCZ refinement. New source attribution and retained component terms: UPSTREAM-KIRILL-C39-CREDITS.md. Earlier release notes remain historical.


## Current selected public frontier and new microstep

The baseline is Isabe11aM00re's public v63sn portfolio (Kaggle run365423520), observed at24.50462. Its Q62 inverse3827b5f0 is byte-identical to SomeJoint's run365412815, on Syed Asad Ali's newer circuit. Its Chemistry NPZ65ec5b26 refines W/H2_I; all15 angle loaders retain their original bytes. Please see UPSTREAM-V63SN-CREDITS.md and UPSTREAM-V63SN-LICENSE.md for the verbatim source notices and earlier lineage.

Artifact-specific attribution correction: the baseline DQI SHA06aa8ca2 is yoyobar's v22 one-CCZ rewrite of Syed's Q891 decoder, as acknowledged by SomeJoint's run365412815. The v63sn source notice describes it as unchanged Syed bytes, but that description does not match the actual06aa artifact. We preserve the notice as evidence and add the accurate selected-artifact attribution here. This release adds one further paid Toffoli-equivalent gate saving on those bytes. We do not claim the upstream decoder, inverse, Chemistry compiler or new public weight refit as our invention.

The historical Q62 inverse contribution by yoyobar with GPT-6 Astra and earlier local tools/refinements remain credited in the notebook timeline. Original notebook code/prose are Apache-2.0. Inherited compiled artifacts retain their source terms and notices; the mixed dataset remains licensed Other. The supplied image is excluded from our code license.
