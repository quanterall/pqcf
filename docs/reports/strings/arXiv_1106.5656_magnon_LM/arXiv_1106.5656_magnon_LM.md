# Three-point functions of giant magnons in the Lunin-Maldacena background, recalculated and checked with Lean 4: the formulas of arXiv:1106.5656

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the structure constant of two finite-size giant magnons and the zero-momentum dilaton in the TsT-deformed AdS₅ × S⁵ background, published by Ahn and Bozhilov [1]. 15 of 16 comparisons with worldsheet integrals, computed in PQCF to about 45 digits, agree with the paper: the Lagrangian, the energy, both angular momenta, both angles, and the expansions for large angular momentum. The exact result (2.12) needs a small correction: the factor in front of E(1 − ε) is χp − χn, not its square root. The expansions (3.10) and (3.11) are right, so they were not computed from the misprinted form. Lean 4 certifies the corrected form for all parameters, once the two moments of the integral are given.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction, TsT transformation

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. The paper [1] extends the result for AdS₅ × S⁵ [11] to the background of Lunin and Maldacena [12], which is dual to an exactly marginal deformation of the gauge theory [13]. The background is obtained by a TsT transformation: a T-duality, a shift with the parameter γ̃, and another T-duality [14] [15]. The finite-size magnons on it were found in [16].

## 2. What is compared

The deformation parameter is written γ with a tilde in the paper; the PDF of this report shows it as a plain γ.

- **Compared**: the sum of the roots, (2.9); the Lagrangian on the solution, page 5; the structure constant (2.12); the charges and angles (2.14) to (2.18); the relations (3.9) for ε and K₁; the expansions (3.10) and (3.11).
- **Not checked**: the physical input: the background and the solution themselves, the vertex operator (2.10), the normalisation, and the dispersion relation (3.12), which the paper takes from the literature. Its derivative (3.13) has the same bracket as (3.11), so the relation (3.1) follows from (3.12) for the expansion that we confirm.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [17] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [18]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The Lagrangian and the charges** are computed from the metric and the B-field of the deformed background and the first integrals of the solution.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [19] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [20] and were checked with lean-check [21].

## 4. Results

15 of the 16 comparisons agree with the paper as printed.

**All rows for the closed forms, and the expansions at p = 1.3, Φ = 0.6, γ̃ = 0.2. At p = 2.2, Φ = 1.1, γ̃ = 0.35 the expansions agree as well.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.9 | χp + χm + χn | 0.9577381 | 0.9577381 | agrees |
| p.5 | Lagrangian on the solution, χ=2/5 | −0.33563516 | −0.33563516 | agrees |
| 2.12 | 𝒞₃ of the dilaton, dyonic, deformed | 4.3876921 | 4.1494049 | differs |
| 2.14 | E | 5.4630795 | 5.4630795 | agrees |
| 2.15 | J₁ | 3.4358166 | 3.4358166 | agrees |
| 2.16 | J₂ | 0.84771763 | 0.84771763 | agrees |
| 2.17 | p1 | 2.2382668 | 2.2382668 | agrees |
| 2.18 | p2 | 0.70495296 | 0.70495296 | agrees |
| 3.9 | K_1, p=1.3 | 0.062576467 | 0.062576467 | agrees |
| 3.9 | ε/ε(J₁,p), p=1.3 | 1 | 1 | agrees |
| 3.10 | 𝒞₃, coefficient of ε, p=1.3 | −9.720862 | −9.720862 | agrees |
| 3.11 | 𝒞₃, coefficient of ε, p=1.3 | −9.720862 | −9.720862 | agrees |

## 5. Correction

**The formula that differs, and what replaces it.**

| eq. | printed | correct |
|---|---|---|
| (2.12), first line in the bracket | {(1 − u²)(1 − γ̃K) − γ̃uvW} √(χp − χn) E(1 − ε) | {(1 − u²)(1 − γ̃K) − γ̃uvW} (χp − χn) E(1 − ε) |

The prefactor 1/√((1 − u²)W(χp − χn)) and the term with K(1 − ε) are right as printed. For γ̃ = 0 and K = 0 one has χn = 0, and the corrected form becomes (3.2) of [11]; the printed one does not. The expansions (3.10) and (3.11) agree with the exact integral, so the square root is a misprint.

## 6. What Lean 4 certifies

**The theorems of magnon_algebra.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| cubic | For all v, u, W, K with u² ≠ 1: the turning points are the roots of a cubic with the coefficients in (2.9) |
| dilaton_integrand | With the Lagrangian of page 5, the integrand of the structure constant is linear in χ |
| dilaton_deformed | The corrected (2.12) follows from the two moments, for all parameters |
| dilaton_deformed_printed_false | The printed form differs from it whenever its coefficient and E are not 0 and χp − χn is not 0 or 1 |

**What is assumed.** The moments 2K/√(χp − χn) and 2(χn K + (χp − χn)E)/√(χp − χn) are standard integrals. They are not proved in Lean but checked numerically. So are the expansions.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov examples/lean/certificates/magnon_*.lean
```

The last command must list the program and three certificates. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1106.5656 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1106.5656_magnon_LM/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1106.5656: 16 comparisons; printed form agrees in 15,
         differs in 1; of 1 corrected forms 1 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1106.5656
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| deformed solution | v = 3/10, u = 2/5, W = 19/20, K = 1/50, γ̃ = 1/5: dfm/0 |
| expansions | p = 1.3, Φ = 0.6, γ̃ = 0.2, and p = 2.2, Φ = 1.1, γ̃ = 0.35: twisted/0; ε = 2⁻⁶⁰: eps/0 |
| normalisation | c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.12) C3 of the dilaton, dyonic, deformed
       4.387692064 4.149404869 DIFFERS
       corrected 4.149404869 agrees (6.5e-47)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh magnon_algebra.lean
```

The image takes 15 to 30 minutes to build the first time. The check takes one to two minutes. LEAN_CHECK_SRC is the folder of erlang-lean4; LEAN_CHECK_MEMORY (8g) is the memory limit. Every theorem must be reported as valid, and the last line must say that all certificates are valid. The script writes the verdicts to examples/lean/results/certificates-DATE.txt and overwrites a file of that name. Our output is in comparison/bozhilov/results/lean.txt.

A valid verdict means that Lean accepts the proof of the statement in the file. Whether the statement is the formula of the paper has to be judged by reading it; the comment before each theorem names its equation.

### Versions

**What our run used.**

| program | version |
|---|---|
| PQCF | the change that adds this report, with the kernel pq_mpk |
| Erlang/OTP, Rust | 27, 1.90.0 |
| erlang-lean4 | commit 43fd20e |
| Lean, Mathlib | 4.36.0, commit fc4f59e of Mathlib |
| machine | aarch64, 20 cores, of which at most 6 were used |

The program is in the folder comparison/bozhilov [22]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The structure constant of the paper is confirmed after a square root is removed from (2.12). Anyone who uses the exact formula should use the corrected form; the expansions can be used as printed.

## References

[1] C. Ahn, P. Bozhilov. Three-point Correlation Function of Giant Magnons in the Lunin-Maldacena background (2011). <https://arxiv.org/abs/1106.5656>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] K. Zarembo. Holographic three-point functions of semiclassical states. JHEP 1009, 030 (2010). <https://arxiv.org/abs/1008.1059>

[6] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[7] R. Roiban, A. A. Tseytlin. On semiclassical computation of 3-point functions of closed string vertex operators in AdS₅ × S⁵. Phys. Rev. D 82, 106011 (2010). <https://arxiv.org/abs/1008.4921>

[8] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[11] C. Ahn, P. Bozhilov. Three-point Correlation functions of Giant magnons with finite size. Phys. Lett. B702, 286 (2011). <https://arxiv.org/abs/1105.3084>

[12] O. Lunin, J. Maldacena. Deforming field theories with U(1) × U(1) global symmetry and their gravity duals. JHEP 0505, 033 (2005). <https://arxiv.org/abs/hep-th/0502086>

[13] R. G. Leigh, M. J. Strassler. Exactly Marginal Operators and Duality in Four Dimensional N=1 Supersymmetric Gauge Theory. Nucl. Phys. B447, 95 (1995). <https://arxiv.org/abs/hep-th/9503121>

[14] S. Frolov. Lax Pair for Strings in Lunin-Maldacena Background. JHEP 0505, 069 (2005). <https://arxiv.org/abs/hep-th/0503201>

[15] L. F. Alday, G. Arutyunov, S. Frolov. Green-Schwarz Strings in TsT-transformed backgrounds. JHEP 0606, 018 (2006). <https://arxiv.org/abs/hep-th/0512253>

[16] C. Ahn, P. Bozhilov. Finite-Size Dyonic Giant Magnons in TsT-transformed AdS₅ × S⁵. JHEP 1007, 048 (2010). <https://arxiv.org/abs/1005.2508>

[17] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[18] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[19] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[20] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[21] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

