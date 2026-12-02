# DF-THC compact groups pipeline

Data and code behind the notebook "DF-THC 10x: Compact Groups From the Hamiltonian". The current result,
(8, 143, 45) at 8 bits, 10.413× on `dfthcsos`, and every claim about it are in the notebook.

- `dfthc_refit/` is the pipeline at one git commit (`dfthc_refit/VERSION`). Its own `README.md` is that
  repository's history: it describes earlier builds (10.03× at (9, 143, 43), and the merge of public groups
  from the earlier notebook "DF-THC: Merge Groups Before Dropping Them"). The compact build does not use the
  merge or any public seed factorization; the files it needs are listed in the notebook.
- The final build is `refit_845.npz`; the steps before it are `seed_8x143x45.npz`, `adam_8x143x45.npz`,
  `rounded_845.npz` and `refined_845.npz`, with their logs.
- Every other table and log is a row or a control in the notebook.

Apache-2.0. The pipeline's module docstrings credit the public work each part builds on; the notebook's last
section lists them all.
