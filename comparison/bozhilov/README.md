# The papers of P. Bozhilov, recalculated

Each formula is read from the paper's LaTeX source and compared with a calculation that does not use it: the worldsheet
integral, the conserved charges, or the exact value at a small ε. The integrals and formulas are computed in Rust (`pq_mpk`)
at 400 bits. The reports, with the corrected formulas, are in [docs/reports/strings](../../docs/reports/strings).

```sh
docker build -t pqcf-dev . && sh comparison/bozhilov/run.sh > out.txt               # all papers, under a minute after the build
sh comparison/bozhilov/run.sh 1212.3485                                             # one paper
rebar3 compile && escript comparison/bozhilov/check.escript 1212.3485               # without Docker; needs Rust
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_algebra.lean magnon_primary1.lean magnon_levels.lean
```

| paper | comparisons | agree as printed | corrected |
| --- | --- | --- | --- |
| [1105.3084](https://arxiv.org/abs/1105.3084) | 43 | 42 | a sign in (3.6) |
| [1106.5656](https://arxiv.org/abs/1106.5656) | 16 | 15 | a square root in (2.12) |
| [1107.2645](https://arxiv.org/abs/1107.2645) | 23 | 23 | none; one new closed form |
| [1108.3812](https://arxiv.org/abs/1108.3812) | 21 | 21 | none |
| [1212.3485](https://arxiv.org/abs/1212.3485) | 59 | 37 | a coefficient for the dilaton with j = 1; the ε terms of (3.14) |
| [1304.2139](https://arxiv.org/abs/1304.2139) | 51 | 32 | the dilaton formula after (3.18); the ε terms for five string levels; (A.3); a bracket in (A.4) |

- `check.escript` runs the program of each family of papers: `hhl_ads5.erl` for these six; `bz.erl` has the shared parts.
- `formulas/ID.config`: the formulas, as LaTeX and as `pq_mpk` trees. `extract.py` makes them from the sources with `rules/`,
  which names the place of each formula and the small changes made to read it. `labels.config` has the printed equation numbers.
- `results/ID.txt`: the output; `results/lean.txt`: lean-check's verdicts.
- `tools/levels_lean.py` writes `magnon_levels.lean`.

`pq_mpk` gives numbers, not proofs. What the certificates prove is written at the head of each file.
