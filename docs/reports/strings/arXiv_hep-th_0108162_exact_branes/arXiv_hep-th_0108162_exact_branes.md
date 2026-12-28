# Exact brane solutions in curved backgrounds, recalculated and checked with Lean 4: the formulas of hep-th/0108162

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the exact solutions for null branes and strings in curved backgrounds that Bozhilov reviewed and extended in a talk [1]. The reference values are computed in PQCF from the Lagrangians, the metrics and numerical integrals. Of 74 formulas compared, 68 agree with the paper, among them the constraint algebra, the BRST charge, the solutions with isometries and the new solution for a string with tension in the Kerr metric. Five others have corrected forms that agree: the position of an index in the equation of motion, a factor in a constraint and the sign of a series for the Kasner metric. We also find that a fixed angle in the Kerr metric is possible only for special values. The central steps are also proved in Lean 4.

**Keywords:** null branes, string theory, exact solutions, Kasner metric, Kerr metric, BRST charge, isometries, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

When the tension of a string or brane goes to zero, it becomes a null brane [2] [3]. Each of its points then moves along a null geodesic, and constraints keep the points together. The talk [1] reviews exact solutions for branes in curved backgrounds. The null branes come from three papers [4] [5] [6], and the strings with tension from two others [7] [8]. New are the null branes for a more general class of metrics, and a string with tension in the Kerr metric. Null strings in the Kerr metric were known before [9]. The other example is the Kasner metric, also in the form that appears in string cosmology [10]. A longer text on null branes is [11].

## 2. What is compared

- **Compared**: for null branes the Lagrangian and its invariance, equations of motion, constraints, brackets, the BRST quantities, the reduction with isometries, the first integrals and the solution; for strings with tension the same, without the brackets; the series for the Kasner metric, and the exponents in the Einstein frame; the string in the Kerr metric, and the orbits r(θ) for zero tension.
- **Not compared**: the signs and conventions of the kinetic terms of the ghosts. The series are tested for zero tension, and with parameters for which they converge.
- **Signs**: we take the upper sign of ±.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian of the null brane is evaluated on three tangent vectors, for a membrane. The momenta and constraints are its derivatives, and the equations of motion its Euler-Lagrange equations. For the string with tension, the same is done with its own Lagrangian.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [12]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py. The multipliers depend on τ and σ, where the paper allows it.

**Brackets.** The bracket of ∫εT₀ and ∫ηT₁ is computed from the functional derivatives of both, for two functions ε and η of σ. The printed right side must be the coefficient of η.

**Ghosts.** Ω(min) is cubic in the ghosts, so we evaluate it on two different ghost functions and antisymmetrise. The constraints with ghosts are its derivatives by the ghosts. {Ω, Ω} = 0 is then a Jacobi identity for three functions, and we test it in this form.

**The Kasner metric.** The reference values are integrals of the velocities from t = 4/5 to 1.

**The Kerr metric.** The velocities follow from the metric and the constant momenta A₀, A₃, and the radial one from the constraint. The Ricci tensor is computed by differences.

**Lean 4** [13] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [14] and were checked with lean-check [15].

## 4. Results

68 of the 74 comparisons agree with the paper as printed. Five others have a corrected form that agrees. The last one shows that θ₀ is not free.

**S.: section without equation numbers. For zeros, the printed side is the claim. Rows with null: and string: are for the reduction with isometries. K is the free index.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 1 | Lagrangian by V | 1.5286434 | 1.5286434 | agrees |
| 3 | Lagrangian by the multipliers | 1.5286434 | 1.5286434 | agrees |
| S.2.1 | equation of motion of X⁰, varying multipliers | 0.16375901 | 0.16375901 | agrees |
| S.2.1 | equation of motion of X¹, varying multipliers | −0.17238609 | −0.17238609 | agrees |
| S.2.1 | equation of motion of X⁰ by V | 0.081879506 | 0.081879506 | agrees |
| S.2.1 | equation of motion of X¹ by V | −0.086193043 | −0.086193043 | agrees |
| S.2.1 | equation of motion of V¹ | 1.786064 | 1.786064 | agrees |
| S.2.1 | constraint of the first multiplier | 5.4400295 | 5.4400295 | agrees |
| S.2.1 | constraint of the multiplier with index 1 | −3.3693377 | −3.3693377 | agrees |
| S.2.3 | equation of motion of X⁰, constant multipliers | −2.0024458 | −2.0024458 | agrees |
| S.2.3 | equation of motion of X¹, constant multipliers | 0.19269788 | 0.19269788 | agrees |
| S.2.3 | F(λ(k)τ + σ(k)): equations of motion, constraints | 0 | 0 | agrees |
| S.2.2 | T₀ by the momenta, from the first multiplier | 1.7181898 | 1.7181898 | agrees |
| S.2.2 | T₁ by the momenta, from the multiplier with index 1 | −1.8935617 | −1.8935617 | agrees |
| S.2.2 | canonical Hamiltonian | 0.94634568 | 0.94634568 | agrees |
| 5 | bracket of T₀ and T₁ | 0.14815873 | 0.14815873 | agrees |
| 5 | bracket of T₁ and T₂ | −0.59368858 | −0.59368858 | agrees |
| S.2.2 | T₀ of the ghosts, from Ω(min) | 0.50217097 | 0.50217097 | agrees |
| S.2.2 | T₁ of the ghosts, from Ω(min) | 0.9022575 | 0.9022575 | agrees |
| S.2.2 | Ω(min) by T of the ghosts and a derivative | −0.27532846 | −0.27532846 | agrees |
| S.2.2 | {Ω, Ω} = 0: Jacobi identity, component 0 | −0.24891262 | −0.24891262 | agrees |
| S.2.2 | {Ω, Ω} = 0: Jacobi identity, component 1 | −0.090277886 | −0.090277886 | agrees |
| S.2.2 | L(GH): the terms with the multipliers | 0.52142538 | 0.52142538 | agrees |
| S.2.2 | L(GF) by the elimination of π | 0.58469808 | 0.58469808 | agrees |
| S.2.1 | invariance: δL is a total derivative | 5.4778595 | 5.4778595 | agrees |
| S.2.3 | null: equation of motion on the ansatz, K = 1 | 2.0017042 | 2.0017042 | agrees |
| S.2.3 | null: 2λ⁰ times the momentum p₀ | −5.2155241 | −5.2155241 | agrees |
| S.2.3 | null: 2λ⁰ times the momentum p₃ | 2.0813015 | 2.0813015 | agrees |
| S.2.3 | null: 2λ⁰ times the momentum p₄ | −0.52194507 | −0.52194507 | agrees |
| S.2.3 | null: equation of motion, a = 1 | 4.3795091 | 4.3795091 | agrees |
| S.2.3 | null: equation of motion, a = 2 | 0.65943432 | 0.65943432 | agrees |
| 11 | null: constraint by h(ab) and V | 1.6167796 | 1.6167796 | agrees |
| S.2.3 | null: Kaluza-Klein form of the metric | 1.6167796 | 1.6167796 | agrees |
| S.2.3 | null: dX⁰/dXᴬ, λ(j)τ + σ(j) fixed | −0.72972099 | −0.72972099 | agrees |
| S.2.3 | null: dX³/dXᴬ, λ(j)τ + σ(j) fixed | 0.12292809 | 0.12292809 | agrees |
| S.2.3 | null: dX⁴/dXᴬ, λ(j)τ + σ(j) fixed | −0.14868523 | −0.14868523 | agrees |
| S.2.3 | null: dτ/dXᴬ | 1.1747447 | 1.1747447 | agrees |
| S.2.3 | null: the constraint on this solution | 0 | 0 | agrees |
| 13 | equation of motion for diagonal h(ab), a = 1 | 5.3031287 | 5.3031287 | agrees |
| 15 | (h(rr) dz(r)/dτ)², for two coordinates α | −4.90625 | −4.90625 | agrees |
| S.3 | string: equation of motion of X⁰ | −1.8892205 | −1.940404 | differs |
| S.3 | string: equation of motion of X¹ | −0.00059937989 | 0.16659315 | differs |
| S.3 | string: Lagrangian, by the inverse metric γ(mn) | 1.9145446 | 1.9145446 | agrees |
| S.3 | string: constraint of λ⁰ | 6.4650578 | 6.4650578 | agrees |
| S.3 | string: constraint of λ¹ | −3.7404243 | −3.7404243 | agrees |
| S.3 | string: first constraint for the ansatz | −6.610451 | −9.6898795 | differs |
| S.3 | string: second constraint for the ansatz | −6.1588569 | −6.1588569 | agrees |
| S.3 | string: equation of motion on the ansatz, K = 0 | −1.0112432 | −1.0112432 | agrees |
| S.3 | string: equation of motion on the ansatz, K = 1 | 1.8513634 | 1.8513634 | agrees |
| S.3 | string: 2λ⁰ times the momentum p₀ | −7.0577198 | −7.0577198 | agrees |
| S.3 | string: 2λ⁰ times the momentum p₃ | 1.8118958 | 1.8118958 | agrees |
| S.3 | string: 2λ⁰ times the momentum p₄ | 0.21299656 | 0.21299656 | agrees |
| S.3 | string: equation of motion, a = 1 | 4.3956759 | 4.3956759 | agrees |
| S.3 | string: equation of motion, a = 2 | 0.68406978 | 0.68406978 | agrees |
| S.3 | string: constraint by h(ab) and V | 1.0822897 | 1.0822897 | agrees |
| S.3 | string: dX⁰/dXᴬ, λ¹τ + σ fixed | −0.23391764 | −0.23391764 | agrees |
| S.3 | string: dX³/dXᴬ, λ¹τ + σ fixed | −0.36854685 | −0.36854685 | agrees |
| S.3 | string: dX⁴/dXᴬ, λ¹τ + σ fixed | −0.90196043 | −0.90196043 | agrees |
| S.3 | string: dτ/dXᴬ | 2.7747971 | 2.7747971 | agrees |
| S.3 | string: the constraint on this solution | 0 | 0 | agrees |
| S.4 | T = 0, q₁ > q₂: I⁰(1) - I⁰(4/5) | −0.21933003 | 0.21933003 | differs |
| S.4 | T = 0, q₁ > q₂: I¹(1) - I¹(4/5) | −0.26858726 | 0.26858726 | differs |
| S.4 | T = 0, q₁ &lt; q₂: I⁰(1) - I⁰(4/5) | 0.21933003 | 0.21933003 | agrees |
| S.4 | T = 0, q₁ &lt; q₂: I¹(1) - I¹(4/5) | 0.23428563 | 0.23428563 | agrees |
| S.4 | Kasner exponents in Einstein frame, sum | 1 | 1 | agrees |
| S.4 | Kasner exponents in Einstein frame, sum of squares | 0.35147392 | 0.35147392 | agrees |
| S.4 | Kerr: Ricci tensor, sum of squares | 0 | 0 | agrees |
| S.4 | Kerr: D₂, from the constraint | −499.02031 | −499.02031 | agrees |
| S.4 | Kerr: dI⁰/dr | −1.6663523 | −1.6663523 | agrees |
| S.4 | Kerr: dI³/dr | −0.006098024 | −0.006098024 | agrees |
| S.4 | Kerr: dI₀/dr | 0.28675244 | 0.28675244 | agrees |
| S.4 | Kerr orbit: E₂ at θ = 1 and 5/4 | 0.74024207 | 0.74024207 | agrees |
| S.4 | Kerr orbit: E₁, from the null condition | 32.914171 | 32.914171 | agrees |
| S.4 | Kerr, T = 0: equation of θ at θ₀ = 1 | 0 | 0.066860811 | differs |

## 5. The corrections

**The equation of motion of the string.** In Section 3, the left side has a lower free index L, and the right side an upper index K. The right side must be multiplied by g(LK).

**The first constraint of the string.** After the ansatz is inserted, the mixed term has the factor 2λ⁰T, not 4λ⁰T. The results that follow in the paper use the right factor. The same misprint is in the earlier papers, see the reports on [7] [8].

**The Kasner series.** For q₁ > q₂, the series must be added and not subtracted, as for q₁ &lt; q₂. This too comes from [8]. The same holds for I₀. The solution has ± in front of all these functions, so it stays valid. But as printed, the functions for q₁ > q₂ have the opposite sign to the integrals that they stand for.

## 6. What was confirmed

**The Kerr string.** All integrals of the new solution are right, with the function D₂. So are the functions E₁ and E₂ of the orbits.

**The angle θ₀.** The solution keeps θ at a constant value θ₀. The equation of motion for θ then has to hold as well, and it restricts θ₀. The table shows for zero tension that it fails at θ₀ = 1. There it holds for θ₀ = π/2, or for (a A₀ sin²θ₀)² = A₃². With tension, θ₀ = π/2 always works, because the metric is symmetric about this plane. The same condition applies to every solution with one varying coordinate. The conditions (14) of the paper do not contain it.

**The Einstein frame.** With w = 1 − 𝒦/2, the exponents in the Einstein frame are (q − 𝒦/2)/w. Their sums have the printed form if ℬ and 𝒦 are divided by w.

## 7. What Lean 4 certifies

**The theorems of null_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integrals | The momenta of x⁰ and x³ are −C₁C³ and C₁C⁰ |
| fixed_coordinate | A coordinate y can be fixed only if g(rr)V does not change with y |
| kerr_cone | Kerr: θ₀ = π/2, or (a C³ sin²θ₀)² = (C⁰)² |
| kerr_potential | V(r) of the Kerr metric as a difference of two terms with squares |
| ghost_jacobi | {Ω, Ω} = 0 for one space dimension, as a Jacobi identity |
| einstein_frame | Kasner exponents from the string frame to the Einstein frame |

**What is assumed.** The series, the integrals and the equations of motion are checked numerically and not in Lean.

## 8. Limitations

- Agreement shows that a formula follows from the action of the brane. We do not ask if the background fields solve the equations of supergravity.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/null_branes.erl examples/lean/certificates/null_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0108162 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0108162_exact_branes/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0108162: 74 comparisons; printed form agrees in 68,
         differs in 6; of 5 corrected forms 5 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0108162
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, at x¹, x² = 3/7, 5/9 |
| point and multipliers | τ, σ¹, σ² = 1/2, 2/3, 1/4; λ⁰, λ¹, λ² are linear functions: q0/0, lv/1 |
| fields | polynomials of second degree: xf/1 |
| reduction | λ⁰, λ¹ = 2/3, 3/10, and T = 1/8 for the string: pr/0 in probe_strings.erl; null solution with momenta (3, 1/5, −1/7): nullsol/1 |
| Kasner series | series/1 in strings_d.erl; exponents (3/10, 2/5, 1/5) for the frames: cosmos/1 |
| Kerr metric | M, a = 1, 3/5 at r = 5, θ = 1; A₀, A₃, C⁰ = 7/2, 3/5, 1/6, C³ from A₀C⁰ + A₃C³ = 0; d = 9: kerr/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.4 T = 0, q_1 > q_2: I^0(1) - I^0(4/5)
       -0.2193300271 0.2193300271 DIFFERS
       corrected 0.2193300271 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  null_branes.lean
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

The program is in the folder comparison/bozhilov [16]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 10. Conclusion

The general theory, the solutions with isometries and the new string solution in the Kerr metric are right. One index, one factor and one sign have to be changed in the part on strings and in the Kasner series. The solutions with a fixed coordinate need one more condition, which selects the equatorial plane or special angles in the Kerr metric.

## References

[1] P. Bozhilov. Exact Brane Solutions in Curved Backgrounds (2001). <https://arxiv.org/abs/hep-th/0108162>

[2] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[3] P. Saltsidis. Tensionless p-branes with manifest conformal invariance. Phys.Lett. B401 (1997) 21-29. <https://arxiv.org/abs/hep-th/9702081>

[4] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[5] P. Bozhilov, B. Dimitrov. Null Strings and Membranes in Demianski-Newman Background. Phys.Lett. B472 (2000) 54-58. <https://arxiv.org/abs/hep-th/9909092>

[6] P. Bozhilov. Null Branes in String Theory Backgrounds. Phys.Rev. D62 (2000) 105001. <https://arxiv.org/abs/hep-th/9911210>

[7] P. Bozhilov. Exact String Solutions in Curved Backgrounds (2000). <https://arxiv.org/abs/hep-th/0008006>

[8] P. Bozhilov. Exact String Solutions in Nontrivial Backgrounds. Phys.Rev. D65 (2002) 026004. <https://arxiv.org/abs/hep-th/0103154>

[9] P. I. Porfyriadis, D. Papadopoulos. Null Strings in Kerr Spacetime. Phys.Lett. B417 (1998) 27-32. <https://arxiv.org/abs/hep-th/9707183>

[10] J. E. Lidsey, D. Wands, E. J. Copeland. Superstring Cosmology. Phys. Rept. 337, 343 (2000). <https://arxiv.org/abs/hep-th/9909061>

[11] P. Bozhilov. Null p-Branes (2000). <https://arxiv.org/abs/hep-th/0011032>

[12] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[13] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[14] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[15] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[16] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

