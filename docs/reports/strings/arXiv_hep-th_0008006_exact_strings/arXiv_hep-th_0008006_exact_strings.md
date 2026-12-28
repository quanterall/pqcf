# Exact string solutions in curved backgrounds, recalculated and checked with Lean 4: the formulas of hep-th/0008006

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the reduction of string dynamics in backgrounds with Killing vectors and the exact solutions that follow, published by Bozhilov [1]. The reference values are computed in PQCF from the gauge-fixed string Lagrangian in a background without further symmetry. Of 44 formulas compared, 38 agree with the paper, among them all equations of motion, the first integrals and the exact solution. Corrections are needed for a factor in a constraint, a term for two isometries, and a sign in the example for null strings. The momenta of the reduced Lagrangian are not conserved, but the solution does not use them. The central steps are also proved in Lean 4.

**Keywords:** string theory, curved backgrounds, Killing vectors, exact solutions, null strings, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

The equations of motion of a string in a curved background are nonlinear partial differential equations. In general, they can only be solved approximately [2] [3] [4]. Some exact solutions hold in every background [5]. Others use the symmetries of special ones: rings in cosmological and black hole backgrounds [6], circular strings and their stability [7], strings in de Sitter space [8] [9] and in the black hole of 2+1 dimensions [10] [11], and strings on AdS₃ with torsion [12] [13] [14].

The paper [1] looks for solutions without fixing the background. It only assumes one or more Killing vectors. An ansatz reduces the string to a particle with one parameter. For one varying coordinate, the solution is an integral. The example is a cosmological background of Kasner type. The later papers of the author on branes start from the same idea [15].

## 2. What is compared

- **Compared**: the action, the equations of motion with variable and with constant multipliers, both ansatzes with constraints and reduced Lagrangians, the first integrals, the reduced equations (12), (13) and (15), the solution (18), and the integrals of the example in both limits.
- **Not checked numerically**: the first integrals under the conditions (17). Lean shows them for the coordinate yʳ and two further ones.
- **Signs**: we take the upper sign of ± everywhere. The lower one follows by T → −T.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The gauge-fixed Lagrangian is evaluated on two tangent vectors. The constraints are its derivatives by the multipliers, the momenta its derivatives by the velocities, and the equations of motion its Euler-Lagrange equations. For Section 2, the five fields are polynomials in τ and σ.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

38 of the 44 comparisons agree with the paper as printed. Of the other six, five have a corrected form, and these agree. The sixth is a momentum that is not conserved, treated in the next section.

**S.: section without equation numbers. Coordinates 0, 3, 4 are the isometries, and 1, 2 the others. For zeros, the printed side is the claim.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.2 | Lagrangian, by the inverse metric γᵐⁿ | 1.9145446 | 1.9145446 | agrees |
| S.2 | equation of motion of X⁰, varying λᵐ | 0.18193986 | 0.18193986 | agrees |
| S.2 | equation of motion of X¹, varying λᵐ | 0.015823768 | 0.015823768 | agrees |
| 2 | constraint of λ⁰ | 6.4650578 | 6.4650578 | agrees |
| 3 | constraint of λ¹ | −3.7404243 | −3.7404243 | agrees |
| 4 | equation of motion of X⁰ | 0.43237165 | 0.43237165 | agrees |
| 4 | equation of motion of X¹ | −0.066461661 | −0.066461661 | agrees |
| S.2 | F(w₊): equation of motion of X¹ | 0 | 0 | agrees |
| S.2 | first constraint for the ansatz (5) | −6.610451 | −9.6898795 | differs |
| S.2 | second constraint for the ansatz (5) | −6.1588569 | −6.1588569 | agrees |
| 7 | the condition on the constraint surface | 0 | 0 | agrees |
| S.2 | reduced Lagrangian L(τ) on (7) | 0.89181593 | 0.89181593 | agrees |
| S.2 | dp₀/dτ for L(τ), times 2λ⁰ | 0 | −0.056527103 | differs |
| S.2 | first constraint for the ansatz (8) | −3.2875028 | −3.2875028 | agrees |
| S.2 | second constraint for the ansatz (8) | 1.0276484 | 1.0276484 | agrees |
| 9 | first constraint on (9), by g(z′, z′) | −3.4500915 | −3.4500915 | agrees |
| 9 | second constraint on (9), by g(z′, z′) | 3.0441984 | 3.0441984 | agrees |
| 9 | the condition on the constraint surface | 0 | 0 | agrees |
| S.2 | reduced Lagrangian L(σ) on (9) | −0.9946299 | −0.9946299 | agrees |
| 10 | equation of motion on the ansatz, K = 0 | −1.0112432 | −1.0112432 | agrees |
| 10 | equation of motion on the ansatz, K = 1 | 1.8513634 | 1.8513634 | agrees |
| 11 | 2 λ⁰ times the momentum p₀ | −7.0577198 | −7.0577198 | agrees |
| 11 | 2 λ⁰ times the momentum p₃ | 1.8118958 | 1.8118958 | agrees |
| 11 | 2 λ⁰ times the momentum p₄ | 0.21299656 | 0.21299656 | agrees |
| S.3 | C·A, times -1: the condition (7) | 0 | 0 | agrees |
| 12 | equation of motion, a = 1 | 4.3956759 | 4.3956759 | agrees |
| 12 | equation of motion, a = 2 | 0.68406978 | 0.68406978 | agrees |
| 13 | constraint by h(ab) and V | 1.0822897 | 1.0822897 | agrees |
| S.5 | Kaluza-Klein form of the metric | 1.0822897 | 1.0822897 | agrees |
| S.3 | h₁₁ for two isometries | 2.6821608 | 2.6821608 | agrees |
| S.3 | h₁₂ for two isometries | 0.24174728 | 0.2384119 | differs |
| 15 | equation of motion for diagonal h(ab), a = 1 | 5.3031287 | 5.3031287 | agrees |
| 18 | dX⁰/dXᴬ, λ¹τ + σ fixed | −0.23391764 | −0.23391764 | agrees |
| 18 | dX³/dXᴬ, λ¹τ + σ fixed | −0.36854685 | −0.36854685 | agrees |
| 18 | dX⁴/dXᴬ, λ¹τ + σ fixed | −0.90196043 | −0.90196043 | agrees |
| 18 | dτ/dXᴬ | 2.7747971 | 2.7747971 | agrees |
| 18 | the constraint on this solution | 0 | 0 | agrees |
| S.4 | integrand of I³ | 0.80434016 | 0.80434016 | agrees |
| S.4 | I⁰ for T = 0 | −5.3040446 | 1.8582047 | differs |
| S.4 | I¹ for T = 0 | 2.795975 | 1.2194562 | differs |
| S.4 | I³ for T = 0 | −5.5138233 | 2.6627138 | differs |
| S.4 | I⁰ for large T, at T = 2⁴⁰ | 1.2084446e−12 | 1.2084446e−12 | agrees |
| S.4 | I¹ for large T, at T = 2⁴⁰ | 8.9202821e−13 | 8.9202821e−13 | agrees |
| S.4 | I³ for large T, at T = 2⁴⁰ | 1.6497556e−12 | 1.6497556e−12 | agrees |

## 5. The reduced Lagrangian

After (7), the paper inserts the constraint (7) into the Lagrangian and finds

L(τ) ∝ (1/(4λ⁰)) (g(v, v) − 2(2λ⁰T)² g(C, C)).

with v = dy/dτ. As a number, this is right. But a constraint must not be used in a Lagrangian before the variation. The momenta of L(τ) are g(v) without the term with C. The paper says that they are conserved. They are not: the conserved ones are those of (11), g(v) + 2λ⁰T g(C). With a changing metric, both can be constant only for TC = 0, that is for null strings.

The sections that follow do not use L(τ). They start from the full equations (10) and (11), and these are right. The same remark holds for L(σ).

## 6. The corrections

**The first constraint for the ansatz (5).** The factor of the bracket is ±4λ⁰T and not ±2λ⁰T. The second constraint says that the bracket contracted with C is zero, so (6) and (7) do not change.

**Two isometries.** In the formula for h(ab) after (13), the mixed term must be symmetric in a and b:

g(aq) g(qs) g(sb) + g(as) g(qs) g(qb) instead of 2 g(aq) g(qs) g(sb).

For a = b there is no difference.

**The example for T = 0.** In Iᴹ, the first term in the bracket has the wrong sign. With q for the exponent of the coordinate, it is

−t^(2/3 − 2q)/((q − 1/3)A) ₂F₁(1/2, q − 1/3; q + 2/3; −1/(A²t²)).

With this sign, Iᴹ vanishes at t = t₀ and equals the integral. The three formulas for large T are right.

## 7. What Lean 4 certifies

**The theorems of wzw_strings.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_constraint | The first constraint for the ansatz (5), with the factor 4λ⁰T |
| sigma_constraints | The two constraints for the ansatz (8) are equivalent to (9) and g(z′, z′) = 0 |
| reduced_momentum | Both momenta are constant with a changing metric only for TC = 0 |
| two_isometries | h(ab) for two isometries, with the symmetric mixed term |
| radial_first_integral | The first integral of the coordinate yʳ, for two further coordinates |

**What is assumed.** The Euler-Lagrange equations and the integrals of the example are checked numerically and not in Lean.

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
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
ls comparison/bozhilov/probe_strings.erl examples/lean/certificates/wzw_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0008006 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0008006_exact_strings/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0008006: 44 comparisons; printed form agrees in 38,
         differs in 6; of 5 corrected forms 5 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0008006
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl at x¹, x² = 3/7, 5/9 |
| multipliers | λ⁰, λ¹ = 2/3, 3/10; T = 3/8: pr/0 |
| ansatz | C = (4/5, −1/3, 3/7): cp/0; velocities v0/0, accelerations w0/0; A = (1/3, −1/5, …) with C·A = 0: am/0 |
| fields of Section 2 | fld/1 at τ, σ = 1/2, 2/3 |
| example | A = (3/5, 4/5, 9/10), C = (1/2, 2/3, 7/8), t₀ = 1/2, t = 3: kasner/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.3 h_12 for two isometries 0.2417472810 0.2384119025 DIFFERS
       corrected 0.2384119025 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  wzw_strings.lean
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

## 10. Conclusion

The reduction and the exact solution (18) are right in a generic background. The reduced Lagrangians have the right value, but not the right equations of motion. The example needs one sign for T = 0.

## References

[1] P. Bozhilov. Exact String Solutions in Curved Backgrounds (2000). <https://arxiv.org/abs/hep-th/0008006>

[2] A. L. Larsen, N. Sánchez. Strings and Multi-Strings in Black Hole and Cosmological Spacetimes (1995). <https://arxiv.org/abs/hep-th/9504007>

[3] H. J. de Vega, N. Sánchez. Lectures on String Theory in Curved Spacetimes (1995). <https://arxiv.org/abs/hep-th/9512074>

[4] H. J. de Vega, I. Giannakis, A. Nicolaidis. String Quantization in Curved Spacetimes: Null String Approach. Mod.Phys.Lett. A10 (1995) 2479-2484. <https://arxiv.org/abs/hep-th/9412081>

[5] O. A. Mattos, V. O. Rivelles. Non-Perturbative Solutions of String Theory in Gravitational Backgrounds. Phys.Rev.Lett. 70 (1993) 1583-1586. <https://arxiv.org/abs/hep-th/9210116>

[6] H. J. de Vega, I. L. Egusquiza. Strings in Cosmological and Black Hole Backgrounds: Ring Solutions. Phys.Rev. D49 (1994) 763-778. <https://arxiv.org/abs/hep-th/9309016>

[7] A. L. Larsen. Circular String-Instabilities in Curved Spacetime. Phys.Rev. D50 (1994) 2623-2630. <https://arxiv.org/abs/hep-th/9311085>

[8] H. J. de Vega, A. L. Larsen, N. Sánchez. Infinitely Many Strings in De Sitter Spacetime: Expanding and Oscillating Elliptic Function Solutions. Nucl.Phys. B427 (1994) 643-668. <https://arxiv.org/abs/hep-th/9312115>

[9] A. L. Larsen, N. Sanchez. Sinh-Gordon, Cosh-Gordon and Liouville Equations for Strings and Multi-Strings in Constant Curvature Spacetimes. Phys.Rev. D54 (1996) 2801-2807. <https://arxiv.org/abs/hep-th/9603049>

[10] A. L. Larsen, N. Sanchez. Strings Propagating in the 2+1 Dimensional Black Hole Anti de Sitter Spacetime. Phys.Rev. D50 (1994) 7493-7518. <https://arxiv.org/abs/hep-th/9405026>

[11] V. Frolov, S. Hendy, A. L. Larsen. Stationary Strings and Principal Killing Triads in 2+1 Gravity. Nucl.Phys. B468 (1996) 336-354. <https://arxiv.org/abs/hep-th/9602033>

[12] H. J. de Vega, A. L. Larsen, N. Sánchez. Quantum String Dynamics in the conformal invariant SL(2,R) WZWN Background: Anti-de Sitter Space with Torsion. Phys.Rev. D58 (1998) 026001. <https://arxiv.org/abs/hep-th/9803038>

[13] A. L. Larsen, N. Sánchez. From the WZWN Model to the Liouville Equation: Exact String Dynamics in Conformally Invariant AdS Background. Phys.Rev. D58 (1998) 126002. <https://arxiv.org/abs/hep-th/9805173>

[14] J. Maldacena, H. Ooguri. Strings in AdS₃ and the SL(2,R) WZW Model. Part 1: The Spectrum. J. Math. Phys. 42, 2929 (2001). <https://arxiv.org/abs/hep-th/0001053>

[15] P. Bozhilov. Probe Branes Dynamics: Exact Solutions in General Backgrounds. Nucl.Phys. B656 (2003) 199-225. <https://arxiv.org/abs/hep-th/0211181>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

