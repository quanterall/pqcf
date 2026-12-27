# Structure constants of giant magnons in AdS₄ × CP³ (arXiv:1712.04816)

C. Ahn and P. Bozhilov, [arXiv:1712.04816](https://arxiv.org/abs/1712.04816), v2. Each closed form and each finite-size
expansion is compared with its defining worldsheet integral (`pq_quad`, `pq_mp`). The report, with the corrected formulas:
[docs/reports/strings/arXiv_1712.04816_HHL.md](../../docs/reports/strings/arXiv_1712.04816_HHL.md).

```sh
docker build -t pqcf-dev . && sh comparison/hhl/run.sh > hhl.txt            # about 35 s after the build
rebar3 compile && escript comparison/hhl/hhl.escript hhl.txt                # the same without Docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh hhl_background.lean hhl_appell.lean hhl_expansions.lean
```

- `hhl.escript`: the program; the parameters are in `run/1`.
- `results/hhl.txt`: 60 checks. 31 agree as printed, 29 do not, and all 30 corrected values agree.
- `results/lean.txt`: lean-check's verdicts, 3 of 3 certificates valid (41 theorems).

`pq_quad` and `pq_mp` give numbers, not proofs. The certificates cover the algebra of the backgrounds, the appendix's four
reductions of Appell functions, and the expansions' coefficients except eq. (3.21).
