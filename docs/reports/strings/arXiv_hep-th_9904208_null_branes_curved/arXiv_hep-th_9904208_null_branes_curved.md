# Null branes in curved backgrounds, recalculated and checked with Lean 4: the formulas of hep-th/9904208

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the classical theory of null branes in curved backgrounds, and the exact solutions for a null membrane in five spacetimes, published by Bozhilov [1]. The reference values are computed in PQCF from the Lagrangian and the metrics. Of 95 formulas compared, 84 agree with the paper, among them the constraint algebra, the BRST charge and all first integrals. Ten others have corrected forms that agree: the integrals for two coordinates have the wrong sign relative to τ, except for Taub-NUT spacetime. We also find that the solutions with constant θ hold only for special angles, and list them. The central steps are also proved in Lean 4.

**Keywords:** null branes, tensionless strings, constraint algebra, BRST charge, Kerr metric, Taub-NUT metric, exact solutions, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

When the tension of a string or brane goes to zero, it becomes a null brane [2] [3]. Each of its points then moves along a null geodesic, and constraints keep the points together. Null strings have been studied in Schwarzschild [4] and Kerr [5] spacetime, and in cosmological backgrounds [6] [7]. Null membranes were studied in cosmology [8].

The paper [1] treats null branes of any dimension in any gravitational background. It gives the action, the constraints and their algebra, and the quantities needed for BRST quantisation, a method used before for flat space [9]. Then it solves the equations for a membrane in a stationary metric with axial symmetry. The examples are Minkowski, de Sitter, Schwarzschild, Taub-NUT and Kerr spacetime. Later papers extend the solutions [10] [11], and a talk reviews them [12].

## 2. What is compared

- **Compared**: the Lagrangian in both forms and its invariance; the equations of motion and constraints; the Hamiltonian and the brackets; Ω, the constraints with ghosts, the terms of the BRST Lagrangian with the multipliers, and the gauge-fixing term; the reduced equations (15) to (22); the first integrals and the solution (28); all five examples.
- **Not compared**: the signs and conventions of the kinetic terms of the ghosts, and the statements about other papers in the last section.
- **Signs**: we take the upper sign of ±.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian of the null brane is evaluated on three tangent vectors, for a membrane. The momenta and constraints are its derivatives, and the equations of motion its Euler-Lagrange equations.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [13]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py. The multipliers depend on τ and σ, where the paper allows it.

**Brackets.** The bracket of ∫εT₀ and ∫ηT₁ is computed from the functional derivatives of both, for two functions ε and η of σ. The printed right side must be the coefficient of η.

**Ghosts.** Ω(min) is cubic in the ghosts, so we evaluate it on two different ghost functions and antisymmetrise. The constraints with ghosts are its derivatives by the ghosts. {Ω, Ω} = 0 is then a Jacobi identity for three functions, and we test it in this form.

**Orbits.** The velocities follow from the metric and the momenta (−C₁C³, C₁C⁰) of x⁰ and x³. The radial velocity follows from the null condition. The Ricci tensor of each metric is computed by differences.

**Lean 4** [14] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [15] and were checked with lean-check [16].

## 4. Results

84 of the 95 comparisons agree with the paper as printed. Ten others have a corrected form that agrees. The last one shows that θ₀ is not free.

**S.: section without equation numbers. For zeros, the printed side is the claim. The free index of the equations of motion is 0 or 1. The names Minkowski to Kerr mark the examples.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 1 | Lagrangian by V | 1.5286434 | 1.5286434 | agrees |
| 3 | Lagrangian by the multipliers | 1.5286434 | 1.5286434 | agrees |
| 4 | equation of motion of X⁰, varying multipliers | 0.16375901 | 0.16375901 | agrees |
| 4 | equation of motion of X¹, varying multipliers | −0.17238609 | −0.17238609 | agrees |
| S.2 | equation of motion of X⁰ by V | 0.081879506 | 0.081879506 | agrees |
| S.2 | equation of motion of X¹ by V | −0.086193043 | −0.086193043 | agrees |
| S.2 | equation of motion of V¹ | 1.786064 | 1.786064 | agrees |
| 5 | constraint of the first multiplier | 5.4400295 | 5.4400295 | agrees |
| 5 | constraint of the multiplier with index 1 | −3.3693377 | −3.3693377 | agrees |
| 12 | equation of motion of X⁰, constant multipliers | 0.46784502 | 0.46784502 | agrees |
| 12 | equation of motion of X¹, constant multipliers | −0.076554904 | −0.076554904 | agrees |
| S.6 | F(λ(k)τ + σ(k)): equations of motion, constraints | 0 | 0 | agrees |
| S.3 | T₀ by the momenta, from the first multiplier | 1.7181898 | 1.7181898 | agrees |
| S.3 | T₁ by the momenta, from the multiplier with index 1 | −1.8935617 | −1.8935617 | agrees |
| S.3 | canonical Hamiltonian | 0.94634568 | 0.94634568 | agrees |
| 7 | bracket of T₀ and T₁ | 0.14815873 | 0.14815873 | agrees |
| 7 | bracket of T₁ and T₂ | −0.59368858 | −0.59368858 | agrees |
| S.3 | T₀ of the ghosts, from Ω(min) | 0.50217097 | 0.50217097 | agrees |
| S.3 | T₁ of the ghosts, from Ω(min) | 0.9022575 | 0.9022575 | agrees |
| S.3 | Ω(min) by T of the ghosts and a derivative | −0.27532846 | −0.27532846 | agrees |
| S.3 | {Ω, Ω} = 0: Jacobi identity, component 0 | −0.24891262 | −0.24891262 | agrees |
| S.3 | {Ω, Ω} = 0: Jacobi identity, component 1 | −0.090277886 | −0.090277886 | agrees |
| S.3 | L(GH): the terms with the multipliers | 0.52142538 | 0.52142538 | agrees |
| S.3 | L(GF) by the elimination of π | 0.58469808 | 0.58469808 | agrees |
| S.2 | invariance: δL is a total derivative | 5.4778595 | 5.4778595 | agrees |
| 15 | equation of motion of x⁰ | 0.15295365 | 0.15295365 | agrees |
| 15 | equation of motion of x¹ | −0.44517446 | −0.44517446 | agrees |
| 15 | equation of motion of x² | 0.23532749 | 0.23532749 | agrees |
| 15 | equation of motion of x³ | 0.69300828 | 0.69300828 | agrees |
| 15 | first constraint | 0.56338001 | 0.56338001 | agrees |
| 15 | second constraint | −0.84316971 | −0.84316971 | agrees |
| 17 | the ansatz: equation of motion of x⁰ | 0.15295365 | 0.15295365 | agrees |
| 18 | the ansatz: equation of motion of r | −1.2874429 | −1.2874429 | agrees |
| 19 | the ansatz: equation of motion of θ | 1.2561175 | 1.2561175 | agrees |
| 20 | the ansatz: equation of motion of x³ | 0.69300828 | 0.69300828 | agrees |
| 21 | the ansatz: first constraint | 0.56338001 | 0.56338001 | agrees |
| 22 | the ansatz: second constraint | −0.79460893 | −0.79460893 | agrees |
| 24 | the integrand of H, by d ln h | 0.077007812 | 0.077007812 | agrees |
| 25 | dt/dτ | 0.72079472 | 0.72079472 | agrees |
| 25 | dφ/dτ | 0.17247519 | 0.17247519 | agrees |
| 27 | G | 3.7785733 | 3.7785733 | agrees |
| 26 | (dr/dτ)² | −0.068683285 | −0.068683285 | agrees |
| 27 | the integrand for θ | 0.54811529 | 0.54811529 | agrees |
| 25 | dt/dτ, second form | 0.72079472 | 0.72079472 | agrees |
| 25 | dφ/dτ, second form | 0.17247519 | 0.17247519 | agrees |
| 26 | (dr/dτ)², second form | −0.068683285 | −0.068683285 | agrees |
| 28 | W, from the null condition | 0.45298003 | 0.45298003 | agrees |
| 28 | dx⁰/dr | −0.89246424 | 0.89246424 | differs |
| 28 | dx³/dr | −0.21355309 | 0.21355309 | differs |
| 28 | C₁ dτ/dr | 1.4858004 | 1.4858004 | agrees |
| S.5 | Minkowski: dt/dτ | 1.5 | 1.5 | agrees |
| S.5 | Minkowski: dφ/dτ | 0.045193054 | 0.045193054 | agrees |
| S.5 | Minkowski: (dr/dτ)² | 1.97 | 1.97 | agrees |
| S.5 | Minkowski: g₂₂² (dθ/dτ)², at θ = 1 and 5/4 | −0.19320147 | −0.19320147 | agrees |
| S.5 | Minkowski: dx⁰/dr | −1.0081325 | 1.0081325 | differs |
| S.5 | Minkowski: dx³/dr | −0.030373723 | 0.030373723 | differs |
| S.5 | Minkowski: C₁ dτ/dr | 0.80650597 | 0.80650597 | agrees |
| S.5 | de Sitter: R(MN) − 3k g(MN), sum of squares | 0 | 0 | agrees |
| S.5 | de Sitter: dt/dτ | 3 | 3 | agrees |
| S.5 | de Sitter: dφ/dτ | 0.045193054 | 0.045193054 | agrees |
| S.5 | de Sitter: (dr/dτ)² | 2.11 | 2.11 | agrees |
| S.5 | de Sitter: g₂₂² (dθ/dτ)², at θ = 1 and 5/4 | −0.19320147 | −0.19320147 | agrees |
| S.5 | de Sitter: dx⁰/dr | −2.0080831 | 2.0080831 | differs |
| S.5 | de Sitter: dx³/dr | −0.030250468 | 0.030250468 | differs |
| S.5 | de Sitter: C₁ dτ/dr | 0.80323322 | 0.80323322 | agrees |
| S.5 | Schwarzschild: Ricci tensor, sum of squares | 0 | 0 | agrees |
| 29 | Schwarzschild: dt/dτ | 2.5 | 2.5 | agrees |
| 29 | Schwarzschild: dφ/dτ | 0.045193054 | 0.045193054 | agrees |
| 29 | Schwarzschild: (dr/dτ)² | 2.082 | 2.082 | agrees |
| 29 | Schwarzschild: g₂₂² (dθ/dτ)², at θ = 1 and 5/4 | −0.19320147 | −0.19320147 | agrees |
| 29 | Schwarzschild: dx⁰/dr | −1.6747596 | 1.6747596 | differs |
| 29 | Schwarzschild: dx³/dr | −0.030274999 | 0.030274999 | differs |
| 29 | Schwarzschild: C₁ dτ/dr | 0.80388459 | 0.80388459 | agrees |
| 28 | Schwarzschild: equation of θ at θ₀ = 1 | 0 | −0.016121181 | differs |
| 28 | Schwarzschild: equation of θ at θ₀ = π/2 | 0 | 0 | agrees |
| S.5 | Taub-NUT: Ricci tensor, sum of squares | 0 | 0 | agrees |
| S.5 | Taub-NUT: dt/dτ | 2.5026986 | 2.5026986 | agrees |
| S.5 | Taub-NUT: dφ/dτ | 0.075380418 | 0.075380418 | agrees |
| S.5 | Taub-NUT: R⁴ (dr/dτ)² | 1329.4444 | 1329.4444 | agrees |
| S.5 | Taub-NUT: g₂₂² (dθ/dτ)², at θ = 1 and 5/4 | −1.1557572 | −1.1557572 | agrees |
| S.5 | Taub-NUT: U(r) | 959.03061 | 959.03061 | agrees |
| S.5 | Taub-NUT: dx⁰/dr | 1.69113 | 1.69113 | agrees |
| S.5 | Taub-NUT: dx³/dr | 0.050936253 | 0.050936253 | agrees |
| S.5 | Taub-NUT: C₁ dτ/dr | 0.81086713 | 0.81086713 | agrees |
| 28 | Taub-NUT: equation of θ, cos θ₀ = −2l C³/C⁰ | 0 | 0 | agrees |
| S.5 | Kerr: Ricci tensor, sum of squares | 0 | 0 | agrees |
| S.5 | Kerr: dt/dτ | 2.4740304 | 2.4740304 | agrees |
| S.5 | Kerr: dφ/dτ | 0.067596396 | 0.067596396 | agrees |
| S.5 | Kerr: ρ⁴ (dr/dτ)² | 1325.352 | 1325.352 | agrees |
| S.5 | Kerr: g₂₂² (dθ/dτ)², at θ = 1 and 5/4 | −0.037277779 | −0.037277779 | agrees |
| 30 | Kerr: V(r) | 979.29106 | 979.29106 | agrees |
| 30 | Kerr: dx⁰/dr | −1.653978 | 1.653978 | differs |
| 30 | Kerr: dx³/dr | −0.045190614 | 0.045190614 | differs |
| 30 | Kerr: C₁ dτ/dr | 0.80224302 | 0.80224302 | agrees |
| 28 | Kerr: equation of θ, a C³ sin²θ₀ = C⁰ | 0 | 0 | agrees |

## 5. The corrections

**The direction of time.** In the solution (28), τ has the sign ±, and so do x⁰ and x³. The integrands of x⁰ and x³ have the wrong sign relative to that of τ. If t grows with τ, and r grows with τ, then t must grow with r. In flat space, dt/dτ = C₁C³ and dr/dτ = C₁W^(1/2), so dt/dr = +C³W^(−1/2). The same change is needed for Minkowski, de Sitter, Schwarzschild and Kerr spacetime. The Taub-NUT solution has the right signs as printed. So the examples do not agree with each other, and Taub-NUT shows which form is meant. The orbits x³(x⁰) are not affected, because both signs change together.

**The angle θ₀.** The solution (28) keeps the angle θ at a constant value θ₀, and the text treats θ₀ as free. But the equation of motion for θ must hold too. It is

∂(g₂₂G/h)/∂θ = 0 at θ = θ₀,

because r changes and θ does not. This restricts θ₀ in the examples:

**Allowed values of θ₀ for C⁰ ≠ 0. Lean proves the first two rows, and the two factors of the condition for Taub-NUT.**

| background | θ₀ |
|---|---|
| Minkowski, de Sitter, Schwarzschild | π/2 |
| Kerr | π/2, or (a C³ sin²θ₀)² = (C⁰)² |
| Taub-NUT | cos θ₀ = −2l C³/C⁰, or cos θ₀ = −C⁰/(2l C³) |

For Kerr spacetime with a C³ sin²θ₀ = C⁰, the function V(r) becomes ρ₀⁴(C³)². Then dr/dτ = ±C₁C³ is constant. For other angles, the integrals solve the constraint and the equations for t, φ and r, but not the one for θ. The general formulas (25) to (27), with θ varying, are right and cover all these cases.

## 6. What Lean 4 certifies

**The theorems of null_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integrals | The momenta of x⁰ and x³ are −C₁C³ and C₁C⁰ |
| kinetic_term | Their part of the null condition is C₁²G/h |
| time_sign | In flat space, dt/dr is C³/w and not −C³/w |
| fixed_coordinate | A coordinate y can be fixed only if g(rr)V does not change with y |
| equatorial | Flat, de Sitter, Schwarzschild: θ₀ = π/2, or no angular momentum |
| kerr_cone | Kerr: θ₀ = π/2, or (a C³ sin²θ₀)² = (C⁰)² |
| taub_nut_cone | Taub-NUT: the condition for θ₀ has two factors |
| kerr_potential | V(r) of the Kerr metric as a difference of two terms with squares |
| ghost_jacobi | {Ω, Ω} = 0 for one space dimension, as a Jacobi identity |

**What is assumed.** The brackets, the ghosts for two space dimensions and the Ricci tensors are checked numerically and not in Lean.

## 7. Limitations

- Agreement shows that a formula follows from the action of the brane. We do not ask if the background fields solve the equations of supergravity.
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
ls comparison/bozhilov/null_branes.erl examples/lean/certificates/null_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9904208 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_9904208_null_branes_curved/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/9904208: 95 comparisons; printed form agrees in 84,
         differs in 11; of 10 corrected forms 10 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/9904208
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, at x¹, x² = 3/7, 5/9 |
| point and multipliers | τ, σ¹, σ² = 1/2, 2/3, 1/4; λ⁰, λ¹, λ² are linear functions: q0/0, lv/1 |
| fields | polynomials of second degree: xf/1 |
| ghosts | polynomials of σ¹, σ²: eta/2, pg/1 |
| metric (11) | five functions of r and θ, at r, θ = 3/7, 5/9: ge/1, axis/1 |
| constants | C₁, C⁰, C³ = 6/5, 2/3, 5/4: cc/0; C₂ = 7 |
| examples | M, a, l, k = 1, 3/5, 1/3, 1/50 at r = 5, θ = 1 and 5/4: par/1, example/2 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(30) Kerr: dx^0/dr -1.653978042 1.653978042 DIFFERS
       corrected 1.653978042 agrees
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

The general theory of the paper is right: the action, the constraints, their algebra and the BRST quantities. The first integrals of the membrane are right for every metric of the class considered. In the final integrals, one relative sign has to be changed in (28) and in four of the five examples. The solutions with constant θ hold only for special angles, usually the equatorial plane.

## References

[1] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[2] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[3] P. Saltsidis. Tensionless p-branes with manifest conformal invariance. Phys.Lett. B401 (1997) 21-29. <https://arxiv.org/abs/hep-th/9702081>

[4] M. P. Dabrowski, A. L. Larsen. Null Strings in Schwarzschild Spacetime. Phys. Rev. D55, 6409 (1997). <https://arxiv.org/abs/hep-th/9610243>

[5] P. I. Porfyriadis, D. Papadopoulos. Null Strings in Kerr Spacetime. Phys.Lett. B417 (1998) 27-32. <https://arxiv.org/abs/hep-th/9707183>

[6] A. Kuiroukidis, K. Kleidis, D. B. Papadopoulos. String Propagation in Bianchi Type I models: Dynamical anisotropy Damping and Consequences (1998). <https://arxiv.org/abs/hep-th/9812198>

[7] I. Giannakis, K. Kleidis, K. Kuiroukidis, D. Papadopoulos. Anisotropic Null String Cosmologies. Mod.Phys.Lett. A13 (1998) 3169-3178. <https://arxiv.org/abs/gr-qc/9810062>

[8] S. N. Roshchupkin, A. A. Zheltukhin. On a Possibility of Membrane Cosmology (1996). <https://arxiv.org/abs/hep-th/9607119>

[9] P. Bozhilov. Tensionless branes and the null string critical dimension. Mod. Phys. Lett. A13, 2571 (1998). <https://arxiv.org/abs/hep-th/9711136>

[10] P. Bozhilov, B. Dimitrov. Null Strings and Membranes in Demianski-Newman Background. Phys.Lett. B472 (2000) 54-58. <https://arxiv.org/abs/hep-th/9909092>

[11] P. Bozhilov. Null Branes in String Theory Backgrounds. Phys.Rev. D62 (2000) 105001. <https://arxiv.org/abs/hep-th/9911210>

[12] P. Bozhilov. Exact Brane Solutions in Curved Backgrounds (2001). <https://arxiv.org/abs/hep-th/0108162>

[13] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[14] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[15] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[16] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[17] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

