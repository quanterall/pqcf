# Two-spin magnon-like relations from M-theory, recalculated and checked with Lean 4: the formulas of arXiv:hep-th/0612175

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the membrane configurations of Bozhilov [1] whose energy and two angular momenta satisfy relations like those of giant magnons. The reference values are computed in PQCF at more than 390 bits, from the membrane action and from integrals over the worldvolume. All 19 formulas compared agree with the paper: the equation of motion, both solutions, the charges, the three energy-charge relations and the four examples in S⁷. The energy-charge relation is also proved in Lean 4 for all parameters.

**Keywords:** AdS/CFT, membranes, M-theory, strings, PQCF, Rust, Lean 4, reproduction, giant magnons

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Giant magnons [7] with two angular momenta [8] [9] obey E − J₂ = √(J₁² + (λ/π²) sin²(p/2)). For strings on R × S³ this was derived in several ways [10] [11].

Membranes with such a relation were found on a subspace of AdS₄ × S⁷ in [12]. The paper [1] shows that they exist in every background that contains a metric of the type (2.7). The membrane is wound around one angle and rotates in two others. Later work is in [13] and [14].

## 2. What is compared

- **Compared**: K, V and M² in (2.9), (2.10) and (2.17); the solutions (2.11) and (2.18), with Appell’s function F₁; the charges (2.12) to (2.14) and (2.19) to (2.21); the relations (2.15) and (2.22) for membranes and (2.25) for strings; the example of the earlier paper and the three examples with φ₄ = 0 in Section 3.
- **Not checked**: the nine further solutions the paper mentions without formulas, and the remark on AdS₇ × S⁴.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The action and the constraints of the membrane, gauge fixed as in the paper, are evaluated from the metric of the background and the ansatz: G₀₀, G₀₁, G₀₂ and the determinant of the 2 × 2 block, with the derivatives of all coordinates given as numbers. The solution and the charges are integrals over the angle θ, computed by tanh-sinh quadrature [15] to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The limit.** The relations are compared at 1 − M² = 2⁻²⁰⁰, with elliptic integrals and logarithms that keep their accuracy there. E − J₂/c₃ is finite, while E and J₂ grow like log(1 − M).

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

All 19 comparisons agree with the paper as printed.

**S.3: Section 3, which has no equation numbers. M² = 16/25 for the charges, sin θ = 2/5 for the solutions.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.9 | K, f = 1, from det G(ij) | −2.2658679 | −2.2658679 | agrees |
| 2.9 | V, from G₀₀ | 2.6398848 | 2.6398848 | agrees |
| 2.10 | M²: zero of G₀₀ | 0.64 | 0.64 | agrees |
| 2.11 | f = 1: ξ²(θ) | 0.34613866 | 0.34613866 | agrees |
| 2.12 | f = 1: E | 23.658185 | 23.658185 | agrees |
| 2.13 | f = 1: J₁ | 12.25822 | 12.25822 | agrees |
| 2.14 | f = 1: J₂ | 10.314743 | 10.314743 | agrees |
| 2.15 | f = 1: E − J₂/c₃ at M = 1 | 20.868214 | 20.868214 | agrees |
| 2.17 | K, f = sin², from det G(ij) | −0.36253886 | −0.36253886 | agrees |
| 2.18 | f = sin²: ξ²(θ) | 0.071866911 | 0.071866911 | agrees |
| 2.19 | f = sin²: E | 13.02618 | 13.02618 | agrees |
| 2.20 | f = sin²: J₁ | 5.7408656 | 5.7408656 | agrees |
| 2.21 | f = sin²: J₂ | 7.1858168 | 7.1858168 | agrees |
| 2.22 | f = sin²: E − J₂/c₃ at M = 1 | 10.434107 | 10.434107 | agrees |
| 2.25 | string: E − J₂/c₃ at M = 1 | 12.35595 | 12.35595 | agrees |
| S.3 | S⁷, θ fixed: E − J₂/(2 cos θ₀) | 26.420742 | 26.420742 | agrees |
| S.3 | S⁷, φ₄ = 0, ψ₁ and θ fixed | 39.93957 | 39.93957 | agrees |
| S.3 | S⁷, φ₄ = 0, wound on φ₃ | 23.269974 | 23.269974 | agrees |
| S.3 | S⁷, φ₄ = 0, wound on φ₂ | 34.115499 | 34.115499 | agrees |

The charges of the membranes are integrals from θ = 0 to the turning point and back. For the string the paper does not state the range. We took four quarters, a closed string through both poles, which gives the printed factor 4T. An open string with two quarters, like the giant magnon, would give 2T.

## 5. Why the relation holds

At M = 1 the definition (2.10) gives Λ₀⁰ = Λ₀³c₃. The logarithms cancel in E − J₂/c₃, and

E − J₂/c₃ = A Λ₀³c₃, J₁/c₂ = A Λ₀²c₂, A = B/√((Λ₀³c₃)² − (Λ₀²c₂)²).

Thus (E − J₂/c₃)² − (J₁/c₂)² = B². B is 4πT₂c³c₁c₄Λ₁⁴ for f = 1, 2πT₂c³c₁c₄Λ₁⁴ for f = sin²θ, and 4Tc²c₁ for the string, where Λ₁⁴ is the winding number.

## 6. What Lean 4 certifies

**The theorems of membranes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| dispersion | The energy-charge relation at M = 1, for f = 1, f = sin² and the string |

**What is assumed.** The integrals that give A are checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/membranes.erl examples/lean/certificates/membranes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0612175 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0612175_two_spin_membranes/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0612175: 19 comparisons; printed form agrees in 19,
         differs in 0; of 0 corrected forms 0 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0612175
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| background | c, c₁ to c₄ = 7/5, 6/5, 9/10, 11/10, 4/5: bg/0 in membranes.erl |
| membrane | T₂ = 3/10, λ⁰ = 2/3, winding 2, Λ₀² = 3/5, Λ₀³ = 8/5: bg/0 |
| turning point | M² = 16/25 in rows/2; 1 − 2⁻²⁰⁰: near/0 |
| examples in S⁷ | l R = 2/3, θ₀ = 7/10, ψ₁ = 9/10, ψ₂ = 4/5: rows/2 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.22) f = sin^2: E - J2/c3 at M = 1
       10.43410717 10.43410717 agrees (2.8e-61)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  membranes.lean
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

The program is in the folder comparison/bozhilov [20]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

Every formula we compared is right.

## References

[1] P. Bozhilov. A note on two-spin magnon-like energy-charge relations from M-theory viewpoint (2006). <https://arxiv.org/abs/hep-th/0612175>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[8] N. Dorey. Magnon Bound States and the AdS/CFT Correspondence. J. Phys. A39, 13119 (2006). <https://arxiv.org/abs/hep-th/0604175>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] M. Spradlin, A. Volovich. Dressing the Giant Magnon. JHEP 0610, 012 (2006). <https://arxiv.org/abs/hep-th/0607009>

[11] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[12] P. Bozhilov, R. C. Rashkov. Magnon-Like Dispersion Relation from M-Theory. Nucl. Phys. B768, 193 (2007). <https://arxiv.org/abs/hep-th/0607116>

[13] P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). <https://arxiv.org/abs/0704.3082>

[14] P. Bozhilov, R. C. Rashkov. On the multi-spin magnon and spike solutions from membranes. Nucl. Phys. B794, 429 (2008). <https://arxiv.org/abs/0708.0325>

[15] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

