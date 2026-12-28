# Finite-size giant magnons on η-deformed AdS₅ × S⁵, recalculated and checked with Lean 4: the formulas of arXiv:1406.0628

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the finite-size giant magnons with one and two angular momenta on the η-deformed AdS₅ × S⁵ background, published by Ahn and Bozhilov [1]. The reference values are integrals of the conserved densities on the solution, computed in PQCF at more than 390 bits. All 28 comparisons agree with the paper: the four roots of the first integral, the energy, both angular momenta and the angle of the dyonic solution, the small-ε expansions, and the dispersion relation with its leading finite-size correction. Lean 4 proves that the printed symmetric functions of the roots follow from the energy constraint, for all parameters, and the algebra of the leading solution.

**Keywords:** AdS/CFT, giant magnons, dispersion relation, finite-size corrections, PQCF, Rust, Lean 4, reproduction, η-deformation, elliptic integrals

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], giant magnons [5] are the strings dual to the elementary excitations of the spin chain, with one or two angular momenta [6] and of finite size [7]. The string on AdS₅ × S⁵ has a deformation that keeps it integrable [8], of the type of the Yang-Baxter sigma models [9]. Its metric is written with the parameter h = 2η/(1 − η²) in [10], and its spectrum is studied in [11]. Truncations of the model and its supergravity background are the subject of [12] and [13]. The paper [1] finds the finite-size giant magnon on this background and its dispersion relation. The two later papers on structure constants, [14] and [15], start from this solution.

## 2. What is compared

The parameter that the paper writes as η with a tilde is called h in this report: h = 2η/(1 − η²).

- **Compared**: the first integral (3.6); the symmetric functions of the four roots, (3.9) to (3.12); the energy, the angular momenta and the angle, (3.22) to (3.25); χm by ε on page 8 and the three relations (4.1) to (4.3); the expansions (4.5) and (4.7), v₀ in (4.8); the dispersion relation (4.9) and ε as a function of the angular momentum and the momentum, (4.10).
- **Not checked**: the deformed metric and the reduction to R × S³, which are the physical input. The solution ξ(χ), (3.13), and the limit h → 0 were not compared separately.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angle are integrals over χ = cos²θ of the densities on the solution, which follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [16] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [17]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [18] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [19] and were checked with lean-check [20].

## 4. Results

All 28 comparisons agree with the paper as printed. No formula had to be corrected.

**Dyonic solution at v = 3/10, u = 2/5, W = 19/20, K = 1/50, h = 3/4; one spin at v = 3/10, W = 81/100; expansions at p = 1.3, h = 0.75 and p = 2.2, h = 0.4. Energies are divided by the tension, in the expansions by g.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.6 | chi'^2 from the energy constraint, χ=2/5 | 0.40070594 | 0.40070594 | agrees |
| 3.8 | leading coefficient of the quartic: h² | 0.5625 | 0.5625 | agrees |
| 3.9 | symmetric function 1 of the four roots | 3.4576083 | 3.4576083 | agrees |
| 3.10 | symmetric function 2 of the four roots | 2.4344762 | 2.4344762 | agrees |
| 3.11 | symmetric function 3 of the four roots | 0.11153889 | 0.11153889 | agrees |
| 3.12 | symmetric function 4 of the four roots | −0.0017361111 | −0.0017361111 | agrees |
| 3.22 | E, dyonic | 4.5475849 | 4.5475849 | agrees |
| 3.23 | J₁, dyonic | 2.7393439 | 2.7393439 | agrees |
| 3.24 | J₂, dyonic | 0.62290375 | 0.62290375 | agrees |
| 3.25 | angle, dyonic | 2.2606882 | 2.2606882 | agrees |
| p.8 | χm by ε, one spin | 0.05 | 0.05 | agrees |
| 4.1 | relation between the roots, one spin (= 0) | 7.7451838e−121 | 0 | agrees |
| 4.2 | relation between the roots, one spin (= 0) | −1.5490368e−120 | 0 | agrees |
| 4.3 | relation between the roots, one spin (= 0) | 0 | 0 | agrees |
| 4.8 | v₀, p=1.3 | 0.72490694 | 0.72490694 | agrees |
| 4.7 | v, coefficient of ε, p=1.3 | −3.6933847 | −3.6933847 | agrees |
| 4.5 | W₁, p=1.3 | −0.57226654 | −0.57226654 | agrees |
| 4.5 | χp, coefficient of ε, p=1.3 | 5.6554408 | 5.6554408 | agrees |
| 4.10 | eps/ε(J₁,p), p=1.3 | 1 | 1 | agrees |
| 4.9 | E − J₁, leading term, p=1.3 | 1.4653143 | 1.4653143 | agrees |
| 4.9 | E − J₁, coefficient of ε, p=1.3 | −0.19710199 | −0.19710199 | agrees |
| 4.8 | v₀, p=2.2 | 0.42725971 | 0.42725971 | agrees |
| 4.7 | v, coefficient of ε, p=2.2 | −3.7639436 | −3.7639436 | agrees |
| 4.5 | W₁, p=2.2 | −0.92133065 | −0.92133065 | agrees |
| 4.5 | χp, coefficient of ε, p=2.2 | 3.3845526 | 3.3845526 | agrees |
| 4.10 | eps/ε(J₁,p), p=2.2 | 1 | 1 | agrees |
| 4.9 | E − J₁, leading term, p=2.2 | 1.8812229 | 1.8812229 | agrees |
| 4.9 | E − J₁, coefficient of ε, p=2.2 | −0.41650085 | −0.41650085 | agrees |

The three relations between the roots are combinations that must vanish; they do to about 120 digits. The deviations in the expansions are below 1e-15.

## 5. What Lean 4 certifies

**The theorems of magnon_eta.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| quartic | The energy constraint, multiplied by χ(1 − χ)(1 + h²(1 − χ)), is h² times the monic quartic with the printed coefficients (3.9) to (3.12), for all v, u, W, K and h ≠ 0 |
| one_spin_roots | With one spin the roots are 1 + 1/h², 1 − v²W, 1 − W and 0 |
| chi_m_of_eps | χm expressed by ε, χp and χη, page 8 |
| leading_solution | χp = (1 + h²)s/(1 + h²s) at ε = 0, and W₁ = −(1 + h²)s, where s = sin²(p/2) |

The last theorem gives a shorter form of W₁ than the one printed in (4.5).

**What is assumed.** The elliptic forms of the charges and the expansions with log ε are checked numerically and not in Lean.

## 6. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the metric.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov examples/lean/certificates/magnon_*.lean
```

The last command must list the program and four certificates. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1406.0628 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1406.0628_magnon_eta/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1406.0628: 28 comparisons; printed form agrees in 28,
         differs in 0; of 0 corrected forms 0 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1406.0628
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| dyonic solution | v = 3/10, u = 2/5, W = 19/20, K = 1/50: dyo/0 in eta_magnons.erl |
| one-spin solution | v = 3/10, W = 81/100, u = K = 0: one/0 |
| deformation | h = 3/4, that is η = 1/3: h/0; the expansions use the values given with p |
| expansions | p = 1.3 with h = 0.75, and p = 2.2 with h = 0.4: points/0; ε = 2⁻⁶⁰: eps/0 |
| units | α = ω₁ = 1, g = 1, c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.22) E, dyonic 4.547584858 4.547584858 agrees (2.7e-46)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  magnon_eta.lean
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

The program is in the folder comparison/bozhilov [21]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

In the output h is called eta. K₂ is called K here.

## 8. Conclusion

The solution, its charges and the dispersion relation with the leading finite-size correction are confirmed, without corrections.

## References

[1] C. Ahn, P. Bozhilov. Finite-size giant magnons on η-deformed AdS₅ × S⁵ (2014). <https://arxiv.org/abs/1406.0628>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[8] F. Delduc, M. Magro, B. Vicedo. An integrable deformation of the AdS₅ × S⁵ superstring action. Phys. Rev. Lett. 112, 051601 (2014). <https://arxiv.org/abs/1309.5850>

[9] C. Klimcik. Yang-Baxter σ-models and dS/AdS T-duality. JHEP 0212, 051 (2002). <https://arxiv.org/abs/hep-th/0210095>

[10] G. Arutyunov, R. Borsato, S. Frolov. S-matrix for strings on η-deformed AdS₅ × S⁵. JHEP 1404, 002 (2014). <https://arxiv.org/abs/1312.3542>

[11] G. Arutyunov, M. de Leeuw, S. J. van Tongeren. On the exact spectrum and mirror duality of the (AdS₅ × S⁵)_η superstring. Theor. Math. Phys. 182, 23 (2015). <https://arxiv.org/abs/1403.6104>

[12] B. Hoare, R. Roiban, A. A. Tseytlin. On deformations of AdSₙ × Sⁿ supercosets (2014). <https://arxiv.org/abs/1403.5517>

[13] O. Lunin, R. Roiban, A. A. Tseytlin. Supergravity backgrounds for deformations of AdSₙ × Sⁿ supercoset string models (2014). <https://arxiv.org/abs/1411.1066>

[14] C. Ahn, P. Bozhilov. A HHL 3-point correlation function in the η-deformed AdS₅ × S⁵ (2014). <https://arxiv.org/abs/1412.6668>

[15] P. Bozhilov. Some three-point correlation functions in the η-deformed AdS₅ × S⁵. Int. J. Mod. Phys. A30, 1550224 (2016). <https://arxiv.org/abs/1502.00610>

[16] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[17] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[18] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[19] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[20] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[21] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

