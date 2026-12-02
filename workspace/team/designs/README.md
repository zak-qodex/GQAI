# Round 2: design studies (paper first)

Round 1 showed the public designs are at the floor of their own architectures. Round 2
looks for big changes: a new approach, or a public approach with a twist nobody has
priced. Nothing is built until the lead and the user approve a design.

One file per design: `team/designs/<benchmark>-<agent>-<short-name>.md`, using this outline.

1. **Idea** in one paragraph, in plain words. What is new compared with the public design.
2. **Correctness argument**: why the circuit meets the verifier's contract on every
   input it will be tested on (not just typical ones).
3. **Cost table**, stage by stage, next to the public design's measured stage costs
   (from `team/logs/*` and `team/intel.md`): Toffolis (mean per shot), rotations, peak
   qubits, and the resulting benchmark cost and ratio. Mark each number `measured`
   (prototype or simulation), `derived` (exact count from a construction), or
   `estimated`.
4. **The load-bearing claim**: the single cost or feasibility assumption the design
   stands or falls on, and how you tested it (one small prototype gadget is allowed).
5. **Risks and unknowns**, and what would kill the design.
6. **Build estimate**: work needed, and the first milestone that would confirm the
   cost model.
7. **Verdict**: expected ratio versus the public best, with a confidence (low /
   medium / high).

A design that does not beat the public best on paper by at least 10% on its benchmark
is still worth writing down briefly (so nobody repeats it), but mark it `rejected`.
