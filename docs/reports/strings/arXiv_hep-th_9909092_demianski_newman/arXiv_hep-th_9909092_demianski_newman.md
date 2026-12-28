# Null strings and membranes in the Demianski-Newman background, recalculated and checked with Lean 4: the formulas of hep-th/9909092

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the solutions for null strings and membranes in the Demianski-Newman background, published by Bozhilov and Dimitrov [1]. The reference values are computed in PQCF from the Lagrangian and the metric. Of 37 formulas compared, 33 agree with the paper, among them the equations of motion, the constraint algebra and the first integrals. The metric has a misprint: with l² in place of l in one term, its Ricci tensor vanishes, and as printed it does not. In the final integrals, those for t and φ have the wrong sign relative to τ. We also find that the solutions with constant θ hold only for special angles. The central steps are also proved in Lean 4.

**Keywords:** null strings, null membranes, Demianski-Newman metric, NUT parameter, Kerr metric, constraint algebra, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

When the tension of a string or brane goes to zero, it becomes a null brane [2] [3]. Each of its points then moves along a null geodesic, and constraints keep the points together. Null strings have been studied in Schwarzschild [4] and Kerr [5] spacetime, in homogeneous spacetimes [6] and in cosmological backgrounds [7] [8]. Null membranes were studied in cosmology [9].

The paper [1] treats null strings and membranes in the Demianski-Newman metric. This is a vacuum solution with mass M, rotation a and NUT parameter l. It contains the Kerr metric (l = 0) and the NUT metric (a = 0). The general theory and the method come from an earlier paper [10], and the algebra of the constraints also appears for tensionless superbranes [11]. A later paper goes on to string theory backgrounds [12].

## 2. What is compared

- **Compared**: the Lagrangian and its invariance; the equations of motion and constraints; the Hamiltonian, the brackets and Hamilton’s equations; the general solution for a null string in flat space; the metric (9); the first integrals, and the solution (13).
- **Not compared**: the statements about other papers.
- **Signs**: we take the upper sign of ±.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian of the null brane is evaluated on three tangent vectors, for a membrane. The momenta and constraints are its derivatives, and the equations of motion its Euler-Lagrange equations.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [13]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py. The multipliers depend on τ and σ, where the paper allows it.

**Brackets.** The bracket of ∫εT₀ and ∫ηT₁ is computed from the functional derivatives of both, for two functions ε and η of σ. The printed right side must be the coefficient of η.

**Orbits.** The velocities follow from the metric and the momenta (−C₁C³, C₁C⁰) of x⁰ and x³. The radial velocity follows from the null condition. The Ricci tensor of each metric is computed by differences.

**Lean 4** [14] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [15] and were checked with lean-check [16].

## 4. Results

33 of the 37 comparisons agree with the paper as printed. Two others have a corrected form that agrees. The third shows a misprint in the metric, and the row after it the corrected metric. The last one shows that θ₀ is not free.

**S.: section without equation numbers. For zeros, the printed side is the claim. The free index of the equations of motion is 0 or 1. The rows for (11) and (12) use a general metric of the class, and those for (13) the metric (9).**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 1 | Lagrangian by V | 1.5286434 | 1.5286434 | agrees |
| 2 | Lagrangian by the multipliers | 1.5286434 | 1.5286434 | agrees |
| 3 | equation of motion of X⁰, varying multipliers | 0.16375901 | 0.16375901 | agrees |
| 3 | equation of motion of X¹, varying multipliers | −0.17238609 | −0.17238609 | agrees |
| S.2 | equation of motion of X⁰ by V | 0.081879506 | 0.081879506 | agrees |
| S.2 | equation of motion of X¹ by V | −0.086193043 | −0.086193043 | agrees |
| S.2 | equation of motion of V¹ | 1.786064 | 1.786064 | agrees |
| 4 | constraint of the first multiplier | 5.4400295 | 5.4400295 | agrees |
| 5 | constraint of the multiplier with index 1 | −3.3693377 | −3.3693377 | agrees |
| 8 | equation of motion of X⁰, constant multipliers | 0.46784502 | 0.46784502 | agrees |
| 8 | equation of motion of X¹, constant multipliers | −0.076554904 | −0.076554904 | agrees |
| S.2 | F(λ(k)τ + σ(k)): equations of motion, constraints | 0 | 0 | agrees |
| S.2 | T₀ by the momenta, from the first multiplier | 1.7181898 | 1.7181898 | agrees |
| S.2 | T₁ by the momenta, from the multiplier with index 1 | −1.8935617 | −1.8935617 | agrees |
| S.2 | canonical Hamiltonian | 0.94634568 | 0.94634568 | agrees |
| 6 | bracket of T₀ and T₁ | 0.14815873 | 0.14815873 | agrees |
| 6 | bracket of T₁ and T₂ | −0.59368858 | −0.59368858 | agrees |
| 7 | Hamiltonian equation for X¹ | 0.37307016 | 0.37307016 | agrees |
| 7 | Hamiltonian equation for p₀ | −0.75829639 | −0.75829639 | agrees |
| 7 | Hamiltonian equation for p₁ | −0.3271664 | −0.3271664 | agrees |
| S.2 | flat space: first equation on the general solution | 0.008275705 | 0.008275705 | agrees |
| S.2 | flat space: second equation on the general solution | −0.066121944 | −0.066121944 | agrees |
| 11 | the integrand of H, by d ln h | 0.077007812 | 0.077007812 | agrees |
| 11 | dt/dτ | 0.72079472 | 0.72079472 | agrees |
| 11 | dφ/dτ | 0.17247519 | 0.17247519 | agrees |
| 12 | G | 3.7785733 | 3.7785733 | agrees |
| S.3 | (dr/dτ)² | −0.068683285 | −0.068683285 | agrees |
| 12 | the integrand for θ | 0.54811529 | 0.54811529 | agrees |
| 9 | Ricci tensor, sum of squares | 0 | 3.9351081e−7 | differs |
| 9 | the same with Mr + l² for Mr + l | 0 | 0 | agrees |
| 9 | g₀₃ for l = 0, by the Kerr metric | −0.14120248 | −0.14120248 | agrees |
| S.3 | g₂₂/g₁₁ does not depend on θ | 15.138889 | 15.138889 | agrees |
| 13 | W, from the null condition | 1.5130926 | 1.5130926 | agrees |
| 13 | dt/dr | −1.6830347 | 1.6830347 | differs |
| 13 | dφ/dr | −0.064319439 | 0.064319439 | differs |
| 13 | C₁ dτ/dr | 0.8129564 | 0.8129564 | agrees |
| 13 | equation of θ at θ₀ = 1 | 0 | −0.064147128 | differs |

## 5. The corrections

**The metric.** The components g₀₃ and g₃₃ contain 2(Mr + l)a sin²θ. Here l is added to Mr, which is a length squared. With Mr + l², the Ricci tensor vanishes, and with the printed form it does not. The same change is needed in the function 𝒜₀ of the solution (13). For l = 0, both forms give the Kerr metric.

**The direction of time.** In the solution (13), the integrands of t and φ have the wrong sign relative to that of τ. If t grows with τ, and r grows with τ, then t must grow with r. In flat space, dt/dτ = C₁C³ and dr/dτ = C₁W^(1/2), so dt/dr = +C³W^(−1/2). The same happens in the earlier paper [10], see the report on it. The orbits φ(t) are not affected.

**The angle θ₀.** The solution (13) keeps the angle θ at a constant value θ₀, and the text treats θ₀ as free. But the equation of motion for θ must hold too. It is

∂(g₂₂G/h)/∂θ = 0 at θ = θ₀,

because r changes and θ does not. For the parameters of our test, it does not hold at θ₀ = 1. For l = 0, it gives θ₀ = π/2, or (a C³ sin²θ₀)² = (C⁰)². For a = 0, the condition has two factors, as for the Taub-NUT metric. In all other cases θ varies, and (12) and the formula for (dr/dτ)² before it have to be used. These are right.

## 6. What Lean 4 certifies

**The theorems of null_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integrals | The momenta of x⁰ and x³ are −C₁C³ and C₁C⁰ |
| kinetic_term | Their part of the null condition is C₁²G/h |
| time_sign | In flat space, dt/dr is C³/w and not −C³/w |
| fixed_coordinate | A coordinate y can be fixed only if g(rr)V does not change with y |
| kerr_cone | Kerr: θ₀ = π/2, or (a C³ sin²θ₀)² = (C⁰)² |
| taub_nut_cone | Taub-NUT: the condition for θ₀ has two factors |

**What is assumed.** The equations of motion, the brackets and the Ricci tensor are checked numerically and not in Lean.

## 7. Limitations

- Agreement shows that a formula follows from the action of the brane. We do not ask if the background fields solve the equations of supergravity.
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
ls comparison/bozhilov/null_branes.erl examples/lean/certificates/null_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9909092 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_9909092_demianski_newman/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/9909092: 37 comparisons; printed form agrees in 33,
         differs in 4; of 2 corrected forms 2 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/9909092
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, at x¹, x² = 3/7, 5/9 |
| point and multipliers | τ, σ¹, σ² = 1/2, 2/3, 1/4; λ⁰, λ¹, λ² are linear functions: q0/0, lv/1 |
| fields | polynomials of second degree: xf/1 |
| flat null string | multipliers 2e(s)/5 and 3e(s)/2 with s = σ, at τ, σ = 2/7, 3/5: hameq/1 |
| general metric | five functions of r and θ, at r, θ = 3/7, 5/9: ge/1, first/3 |
| constants | C₁, C⁰, C³ = 6/5, 2/3, 5/4: cc/0 |
| metric (9) | M, a, l = 1, 1/2, 1/3 at r = 5, θ = 1: par/1, demianski/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(13) dt/dr -1.683034655 1.683034655 DIFFERS
       corrected 1.683034655 agrees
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

The program is in the folder comparison/bozhilov [17]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The general theory and the first integrals are right. In the metric, l must be replaced by l² in one place. In the final integrals, one relative sign has to be changed. The solutions with constant θ hold only for special angles.

## References

[1] P. Bozhilov, B. Dimitrov. Null Strings and Membranes in Demianski-Newman Background. Phys.Lett. B472 (2000) 54-58. <https://arxiv.org/abs/hep-th/9909092>

[2] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[3] P. Saltsidis. Tensionless p-branes with manifest conformal invariance. Phys.Lett. B401 (1997) 21-29. <https://arxiv.org/abs/hep-th/9702081>

[4] M. P. Dabrowski, A. L. Larsen. Null Strings in Schwarzschild Spacetime. Phys. Rev. D55, 6409 (1997). <https://arxiv.org/abs/hep-th/9610243>

[5] P. I. Porfyriadis, D. Papadopoulos. Null Strings in Kerr Spacetime. Phys.Lett. B417 (1998) 27-32. <https://arxiv.org/abs/hep-th/9707183>

[6] M. P. Dabrowski, A. L. Larsen. Strings in Homogeneous Background Spacetimes. Phys.Rev. D57 (1998) 5108-5117. <https://arxiv.org/abs/hep-th/9706020>

[7] I. Giannakis, K. Kleidis, K. Kuiroukidis, D. Papadopoulos. Anisotropic Null String Cosmologies. Mod.Phys.Lett. A13 (1998) 3169-3178. <https://arxiv.org/abs/gr-qc/9810062>

[8] A. Kuiroukidis, K. Kleidis, D. B. Papadopoulos. String Propagation in Bianchi Type I models: Dynamical anisotropy Damping and Consequences (1998). <https://arxiv.org/abs/hep-th/9812198>

[9] S. N. Roshchupkin, A. A. Zheltukhin. On a Possibility of Membrane Cosmology (1996). <https://arxiv.org/abs/hep-th/9607119>

[10] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[11] P. Bozhilov. N=1, D=10 Tensionless Superbranes II. Phys.Lett. B454 (1999) 27-30. <https://arxiv.org/abs/hep-th/9901153>

[12] P. Bozhilov. Null Branes in String Theory Backgrounds. Phys.Rev. D62 (2000) 105001. <https://arxiv.org/abs/hep-th/9911210>

[13] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[14] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[15] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[16] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[17] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

