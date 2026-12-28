# Null branes in string theory backgrounds, recalculated and checked with Lean 4: the formulas of hep-th/9911210

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the exact solutions for null branes in string theory backgrounds, published by Bozhilov [1]. The reference values are computed in PQCF from the Lagrangian, the conserved momenta and numerical integrals. Of 40 formulas compared, 36 agree with the paper, among them the reduction with isometries, the general solution for many dimensions and the brane coordinates in the field of a 5-brane. Three others have corrected forms that agree: a sign in the solution for few dimensions when h is negative, and the constant in the time of the 5-brane solution, for which we give a simpler expression. A formula with a matrix exponential holds only if the matrices commute. The central steps are also proved in Lean 4.

**Keywords:** null branes, tensionless branes, solitonic 5-brane, Appell functions, exact solutions, isometries, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

When the tension of a string or brane goes to zero, it becomes a null brane [2] [3]. Each of its points then moves along a null geodesic, and constraints keep the points together. They can be seen as a limit of strong gravity or of high energy. Their quantum theory is treated in [2] [4], and supersymmetric versions in [5] [6] [7].

The paper [1] looks for exact solutions in the backgrounds of string theory. Earlier solutions were for four dimensions [8] [9]. Here the metric may have any dimension. It has two isometries q and s, further isometries α, and depends on the other coordinates. One general solution is given for many dimensions, and one for few. The example is a null brane in the field of a solitonic brane [10], and for the 5-brane in ten dimensions the integrals are done explicitly. For membranes in a cosmological setting see [11].

## 2. What is compared

- **Compared**: the Lagrangian, the equations of motion and constraints; the reduction with the isometries, (11) to (17); the first integrals (21) and (22), for two coordinates k; the solutions (24) and (25); the solitonic brane (26); the 5-brane (27), with its functions F₁, F₂ and ₂F₁; the formulas for a string with tension in the last section.
- **Not compared**: the static solutions, which are only described in the last section, and the remarks on applications.
- **Signs**: we take the upper sign of ±.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian of the null brane is evaluated on three tangent vectors, for a membrane. The momenta and constraints are its derivatives, and the equations of motion its Euler-Lagrange equations.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [12]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py. The multipliers depend on τ and σ, where the paper allows it.

**The reduction.** The blocks (q, s) and α have general metrics that depend on two coordinates. The velocities follow from the constant momenta, and the radial velocity from the null condition.

**The 5-brane.** The reference values are integrals from r₀ to r. In the printed result, the first variable of F₂ is larger than 1. There the series does not converge, and the function has a cut. We use an integral for F₂ and take its real part, which is the same on both sides of the cut. The last ₂F₁ in (27) is treated in the same way.

**Lean 4** [13] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [14] and were checked with lean-check [15].

## 4. Results

36 of the 40 comparisons agree with the paper as printed. Three others have a corrected form that agrees. The fourth shows when a formula with an exponential function is right.

**S.: section without equation numbers. For zeros, the printed side is the claim. The free index of the equations of motion is 0 or 1. For (25), h &lt; 0 and h > 0 are two metrics.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 1 | Lagrangian by V | 1.5286434 | 1.5286434 | agrees |
| 2 | Lagrangian by the multipliers | 1.5286434 | 1.5286434 | agrees |
| 3 | equation of motion of X⁰, varying multipliers | 0.16375901 | 0.16375901 | agrees |
| 3 | equation of motion of X¹, varying multipliers | −0.17238609 | −0.17238609 | agrees |
| 4 | constraint of the first multiplier | 5.4400295 | 5.4400295 | agrees |
| 5 | constraint of the multiplier with index 1 | −3.3693377 | −3.3693377 | agrees |
| 6 | equation of motion of X⁰, constant multipliers | 0.46784502 | 0.46784502 | agrees |
| 6 | equation of motion of X¹, constant multipliers | −0.076554904 | −0.076554904 | agrees |
| 11 | second constraint on the ansatz | 1.1535131 | 1.1535131 | agrees |
| 12 | dy(q)/dτ | 0.64248219 | 0.64248219 | agrees |
| 12 | dy(s)/dτ | 0.39375749 | 0.39375749 | agrees |
| 13 | the integrand of H, by d ln h | 0.0101083 | 0.0101083 | agrees |
| 14 | C² G/h | −0.1699732 | −0.1699732 | agrees |
| 16 | the force on y¹ | −0.059629999 | −0.059629999 | agrees |
| 17 | equation of motion for y¹ | 2.5034 | 2.5034 | agrees |
| 22 | the constraint on (21), (22), for two coordinates k | −0.024477992 | −0.024477992 | agrees |
| 24 | W₀, from the constraint | 0.21659186 | 0.21659186 | agrees |
| 24 | dy(q)/dy(r) | 1.3805115 | 1.3805115 | agrees |
| 24 | dy(s)/dy(r) | 0.84607285 | 0.84607285 | agrees |
| 24 | dτ/dy(r) | 2.1487156 | 2.1487156 | agrees |
| 25 | dy(q)/dy(r), h &lt; 0 | −1.8595361 | 1.8595361 | differs |
| 25 | dy(s)/dy(r), h &lt; 0 | −0.022591639 | 0.022591639 | differs |
| 25 | dτ/dy(r), h &lt; 0 | 0.91820328 | 0.91820328 | agrees |
| 25 | dy(q)/dy(r), h > 0 | −0.67938554 | −0.67938554 | agrees |
| 25 | dy(s)/dy(r), h > 0 | 1.0422392 | 1.0422392 | agrees |
| 25 | dτ/dy(r), h > 0 | 0.87174944 | 0.87174944 | agrees |
| S.4 | string: U₀, from the constraint | 0.2111049 | 0.2111049 | agrees |
| S.4 | string: dy(q)/dy(r) | 1.1081425 | 1.1081425 | agrees |
| S.4 | string: dy(s)/dy(r) | 0.61516874 | 0.61516874 | agrees |
| 15 | dy(α)/dτ, one coordinate or a diagonal metric | 0.66666667 | 0.66666667 | agrees |
| 15 | dy(α)/dτ, a metric that is not diagonal | 0.60038576 | 0.59139785 | differs |
| 26 | dy⁰/dr | 1.230991 | 1.230991 | agrees |
| 26 | dy¹/dr | 0.1953954 | 0.1953954 | agrees |
| 26 | dy³/dr | 0.21981982 | 0.21981982 | agrees |
| 26 | dφ/dr | 0.12514575 | 0.12514575 | agrees |
| 26 | dτ/dr | 0.52195979 | 0.52195979 | agrees |
| 27 | 5-brane: y(μ)(r) − y(μ)(r₀) | 0.58780854 | 0.58780854 | agrees |
| 27 | 5-brane: φ(r) − φ(r₀) | 0.12638131 | 0.12638131 | agrees |
| 27 | 5-brane: τ(2r) − τ(r), the term with F₂ | 1.1241463 | 1.1241463 | agrees |
| 27 | 5-brane: τ(r) − τ(r₀) | −1.2088301 | 0.52401385 | differs |

## 5. The corrections

**The solution (25).** It is written with the root of −g(rr)/(G h). For this, 1/h was combined with the root of h/G, which is right only for h > 0. For h &lt; 0, y(q) and y(s) have the wrong sign relative to τ. When q or s is the time coordinate, as for a black hole, h is negative. The solution (24) has 1/h outside the root and is right for both signs.

**The time of the 5-brane.** In (27), y(μ) and φ are right. For τ, the term with F₂ has the right dependence on r. But the constant terms do not cancel it at r = r₀. For the parameters of our test, the printed result is −1.2088, and the integral is 0.5240. The result is simpler with F₁ at both ends:

τ − τ₀ = ±2 (k₆³/(𝒞²ℰ²))^(1/4) {√r F₁(1/4, 1/2, −3/4; 5/4; −r²/𝒞, −r²/k₆) − √r₀ F₁(1/4, 1/2, −3/4; 5/4; −r₀²/𝒞, −r₀²/k₆)}.

This agrees with the integral. An additive constant in τ has no physical effect, so the solution itself stays valid. Only τ₀ is then not the value at r₀.

## 6. Two conditions

**Several coordinates α.** The velocities of y(α) are printed as an exponential of −∫g⁻¹dg. For one coordinate, or a diagonal metric, this is right. For a general matrix, g and its derivative do not commute, and the formula fails, as the table shows for a 2 × 2 example. The formula that always holds is g(αβ) dy(β)/dτ = constant. In the paper’s example the metric is diagonal.

**Coordinates that are kept fixed.** For (24) and (25), all coordinates y(k) are constant. Their equations of motion then require that g(rr)(C²G/h + V) has a vanishing derivative by y(k) at the chosen point. This is not stated in the paper. For the solitonic brane it holds, because this quantity does not depend on the fixed angles. For black holes it usually selects the equatorial plane, see the report on [8].

## 7. What Lean 4 certifies

**The theorems of null_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integrals | The momenta of x⁰ and x³ are −C₁C³ and C₁C⁰ |
| kinetic_term | Their part of the null condition is C₁²G/h |
| time_sign | In flat space, dt/dr is C³/w and not −C³/w |
| fixed_coordinate | A coordinate y can be fixed only if g(rr)V does not change with y |
| equatorial | Flat, de Sitter, Schwarzschild: θ₀ = π/2, or no angular momentum |
| kerr_cone | Kerr: θ₀ = π/2, or (a C³ sin²θ₀)² = (C⁰)² |

**What is assumed.** The integrals of the 5-brane and the matrix example are checked numerically and not in Lean.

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
sh comparison/bozhilov/run.sh hep-th/9911210 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_9911210_null_branes_strings/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/9911210: 40 comparisons; printed form agrees in 36,
         differs in 4; of 3 corrected forms 3 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/9911210
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, at x¹, x² = 3/7, 5/9 |
| point and multipliers | τ, σ¹, σ² = 1/2, 2/3, 1/4; λ⁰, λ¹, λ² are linear functions: q0/0, lv/1 |
| fields | polynomials of second degree: xf/1 |
| blocks (q, s), α, i | polynomials: bl/1; constants C, C(q), C(s) = 3/2, 4/5, 2/3: k3/0 |
| string with tension | λ⁰, T = 2/3, 1/8: integrands/1 |
| matrix example | rows (2 + t, t²/2) and (t²/2, 3 − t/3), t from 0 to 1: ordered/0 |
| solitonic brane | d, d̃ = 3, 4; k = 5/3; r = 7/4; constants ce/0 |
| 5-brane | ℰ, C⁹, k₆ = 19/10, 7/10, 3; r₀, r = 4/5, 13/10: fivebrane/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(27) 5-brane: tau(r) - tau_0 -1.208830083 0.5240138474 DIFFERS
       corrected 0.5240138474 agrees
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

The reduction, the first integrals and the solution (24) for many dimensions are right, and so are the coordinates of the explicit 5-brane solution. The solution (25) needs a sign for h &lt; 0. The constant in the time of the 5-brane is wrong, and we give a simpler form. The exponential for y(α) needs matrices that commute.

## References

[1] P. Bozhilov. Null Branes in String Theory Backgrounds. Phys.Rev. D62 (2000) 105001. <https://arxiv.org/abs/hep-th/9911210>

[2] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[3] P. Saltsidis. Tensionless p-branes with manifest conformal invariance. Phys.Lett. B401 (1997) 21-29. <https://arxiv.org/abs/hep-th/9702081>

[4] P. Bozhilov. Tensionless branes and the null string critical dimension. Mod. Phys. Lett. A13, 2571 (1998). <https://arxiv.org/abs/hep-th/9711136>

[5] P. Bozhilov. N=1, D=10 Tensionless Superbranes I. Phys.Lett. B440 (1998) 35-42. <https://arxiv.org/abs/hep-th/9806134>

[6] P. Bozhilov. N=1, D=10 Tensionless Superbranes II. Phys.Lett. B454 (1999) 27-30. <https://arxiv.org/abs/hep-th/9901153>

[7] P. Bozhilov. D=10 Chiral Tensionless Super p-Branes. Mod.Phys.Lett. A14 (1999) 1335-1347. <https://arxiv.org/abs/hep-th/9901160>

[8] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[9] P. Bozhilov, B. Dimitrov. Null Strings and Membranes in Demianski-Newman Background. Phys.Lett. B472 (2000) 54-58. <https://arxiv.org/abs/hep-th/9909092>

[10] M. J. Duff, R. R. Khuri, J. X. Lu. String Solitons. Phys. Rept. 259, 213 (1995). <https://arxiv.org/abs/hep-th/9412184>

[11] S. N. Roshchupkin, A. A. Zheltukhin. On a Possibility of Membrane Cosmology (1996). <https://arxiv.org/abs/hep-th/9607119>

[12] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[13] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[14] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[15] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[16] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

