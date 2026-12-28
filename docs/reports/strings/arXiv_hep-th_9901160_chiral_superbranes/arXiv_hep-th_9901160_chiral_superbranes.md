# Chiral tensionless superbranes in ten dimensions, recalculated and checked with Lean 4: the formulas of hep-th/9901160

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the theory of tensionless superbranes with several supersymmetries of the same chirality in ten dimensions, published by Bozhilov [1]. The calculation in PQCF is exact. It uses anticommuting fields, explicit σ-matrices and rational harmonic variables, for two supersymmetries. Of 104 formulas compared, 95 agree with the paper as printed, among them the action, all its symmetries and both solutions of the equations of motion. The other nine agree after a correction. The main one is a product of two σ-matrices in one bracket, which must not be antisymmetrised. It also enters the BRST charge, which squares to zero only with this change. Two further signs do not fit the paper’s own conventions. The central steps are also proved in Lean 4.

**Keywords:** string theory, null branes, extended supersymmetry, kappa-symmetry, harmonic superspace, BRST charge, Grassmann algebra, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

When the tension of a string or brane goes to zero, it becomes a null brane [2] [3] [4]. The paper [1] treats null branes in ten dimensions with N supersymmetries of the same chirality. It combines and extends two papers for N = 1, one about the constraints and the BRST charge [5], and one about the action [6]. The model was announced in [7].

The paper gives the action, with supersymmetry, diffeomorphisms and κ-symmetry [8], and solves the equations of motion. Then it separates the fermionic constraints by harmonic variables [9] [10] [11] [12], and constructs the BRST charge [13]. Related models are in [14] and [15]. The quantum theory is not treated.

## 2. What is compared

We take N = 2.

- **Compared, Lagrangian part**: the action, its symmetries and equations of motion; the algebra of the κ-transformations; the property Γ² = 0; the constraints from the Lagrangian.
- **Compared, Hamiltonian part**: the equations of motion (9), and their solutions (10) and (11); the brackets of the constraints; the conventions for the σ-matrices in the Appendix, with the Fierz identity; the conditions on the harmonics, and the algebra of their rotations; the decomposition of D and the brackets of its parts; the constraints with the variables Ψ, and all their brackets; the ghost parts of the constraints, both forms of Ω, and {Ω, Ω} = 0.
- **Not compared**: the Hamiltonian and Lagrangian with gauge fixing after the BRST charge, the general form of functions of the harmonics in the last section, and brackets that the paper says are zero, except for those in the table.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the printed results. The Poisson brackets are computed from the definition: the constraints are functionals of the fields, and the bracket is a sum of products of their functional derivatives, with the signs for odd variables.

**The calculation is exact and runs in Rust**, in the kernel pq_grass of PQCF [16]. It calculates with polynomials whose coefficients are elements of a Grassmann algebra, that is, with anticommuting numbers, over the complex rational numbers. There are no rounding errors. We added this kernel to PQCF for these papers. Erlang organises the work.

**The fields.** Even fields are polynomials of second degree in the coordinates of the brane. Odd fields are polynomials of first degree, with four anticommuting generators. The coefficients are rational numbers without any pattern. Both sides of an equation are then elements of the algebra. The table shows one number for each side: a fixed linear combination of all coefficients of the element. Two different elements would give the same number only by accident.

**σ-matrices and harmonics.** The σ-matrices are real 16 × 16 matrices. The harmonic variables u and v are obtained from a simple solution of their constraints by rotations and boosts with rational coefficients. An equation with a free spinor index is multiplied by a constant spinor.

**Symmetries.** A symmetry is tested by changing all fields by an infinitesimal amount, a number whose square is zero, and by comparing the Lagrangian before and after. For the diffeomorphisms, the change of L must be a total derivative.

**On the equations of motion.** The commutators of two κ-transformations close only for fields that satisfy the equations of motion. We use an exact solution with nonzero θ and constant V, and check first that it solves the equations.

**The BRST charge.** The charge Ω is a function of all fields, of the harmonics, and of the ghosts. The bracket {Ω, {Ω, z}} must vanish for each variable z. This is the same as {Ω, Ω} = 0, but it shows where a mistake is. For the ghosts of the SO(8) rotations, we take only the indices 1, 2, 3, which form a closed part of the algebra. For the vectors and spinors, the second step is made for the components 1, 4 and 9.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

95 of the 104 comparisons agree with the paper as printed. The other nine have a corrected form that agrees. Six of the nine come from one expression.

**S.: section without equation numbers. App.: appendix. For zeros, the printed side is the claim. The values are linear combinations of all coefficients. In the last rows, z is the variable on which Ω acts twice.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 9 | equation of motion of x | 368.24753 | 368.24753 | agrees |
| 9 | equation of motion of p | 407.70729 | 407.70729 | agrees |
| 9 | equation of motion of θ | −28.810976 | −28.810976 | agrees |
| 9 | equation of motion of p(θ) | 2411.9009 | 2411.9009 | agrees |
| 10 | solution for x in its equation | −2213.9784 | −2213.9784 | agrees |
| 10 | solution for p in its equation | 0 | 0 | agrees |
| 10 | solution for θ in its equation | −9.7348785 | −9.7348785 | agrees |
| 10 | solution for p(θ) in its equation | −1049.8322 | −1049.8322 | agrees |
| 10 | the two forms of the solution for x | 81.685171 | 81.685171 | agrees |
| 11 | solution for x in its equation | −1806.0726 | −1806.0726 | agrees |
| 11 | solution for p in its equation | −311.48754 | −311.48754 | agrees |
| 11 | solution for θ in its equation | 11.471968 | 11.471968 | agrees |
| 11 | solution for p(θ) in its equation | 6285.9837 | 6285.9837 | agrees |
| 5 | the Lagrangian density from the Hamiltonian | −42963.441 | −42963.441 | agrees |
| S.2 | the Lagrangian density in terms of V | −42963.441 | −42963.441 | agrees |
| S.2 | μ⁰ gives the constraint T₀ | 12138.885 | 12138.885 | agrees |
| S.2 | μ¹ gives the constraint T₁ | −10004.414 | −10004.414 | agrees |
| S.2 | the momentum of θ from L | 11348.643 | 11348.643 | agrees |
| S.2 | D(α) = 0 for this momentum | 0 | 0 | agrees |
| S.2 | supersymmetry: variation of Y₁, contracted | 0 | 0 | agrees |
| S.2 | supersymmetry: variation of L | 0 | 0 | agrees |
| 2 | diffeomorphisms: Y₀Y₁ is a tensor | −26345.285 | −26345.285 | agrees |
| S.2 | diffeomorphisms: variation of L | −121783.8 | −121783.8 | agrees |
| 4 | equation of x: variation of L | −239.61921 | −239.61921 | agrees |
| 4 | equation of θ: variation of L | −74564.48 | −74564.48 | agrees |
| 4 | equation of V: variation of L | 53970.768 | 53970.768 | agrees |
| S.2 | the λ-symmetry: variation of L | 0 | 0 | agrees |
| 3 | κ-variation of Y₀Y₁ | −472001.9 | −472001.9 | agrees |
| S.2 | κ-variation of L for any variation of V | 5165701.2 | 5165701.2 | agrees |
| 3 | κ-invariance of L | 0 | 0 | agrees |
| 4 | the test solution of the equations of motion | 0 | 0 | agrees |
| S.2 | commutator of two κ-transformations of θ | −922571.51 | −922571.51 | agrees |
| S.2 | commutator of two κ-transformations of x | −34789967 | −34789967 | agrees |
| S.2 | commutator of two κ-transformations of V | 112782.49 | 112782.49 | agrees |
| S.2 | the square of Γ on the equations of motion | 0 | 0 | agrees |
| S.3 | bracket of T₀ and T₁ | −629.05843 | −629.05843 | agrees |
| S.3 | bracket of T₀ and D | 0 | 0 | agrees |
| S.3 | bracket of T₁ and T₂ | 31.216924 | 31.216924 | agrees |
| S.3 | bracket of T₁ and D | 3926.6026 | 3926.6026 | agrees |
| S.3 | bracket of D and D | 136.94127 | 136.94127 | agrees |
| S.3 | bracket of T₁ and T(α) | 317940.24 | 317940.24 | agrees |
| S.3 | bracket of T(α) and T(β) | 120367.37 | −120367.37 | differs |
| S.3 | dependence of T(α) and T₀ | −2204672.1 | 0 | differs |
| App. | σ-matrices: anticommutator, μ = ν = 0 | −1.45 | −1.45 | agrees |
| App. | σ-matrices: anticommutator, μ = ν = 4 | 1.45 | 1.45 | agrees |
| App. | σ-matrices: anticommutator, μ = 3, ν = 7 | 0 | 0 | agrees |
| App. | symmetry of σ(μ) | −3.6 | −3.6 | agrees |
| App. | symmetry of σ(μνρ) | 3.675 | 3.675 | agrees |
| App. | symmetry of σ with five indices | −0.75 | −0.75 | agrees |
| App. | product of σ(μ) and σ(νρ) | −0.2 | −0.2 | agrees |
| App. | product of σ(μ) and σ(νρλ) | 3.95 | 3.95 | agrees |
| App. | Fierz identity | 0 | 0 | agrees |
| App. | Γ¹¹: the two blocks have opposite signs | 0.725 | 0.725 | agrees |
| S.3 | harmonics: squares of u(+) and u(−) | 0 | 0 | agrees |
| S.3 | harmonics: product of u(+) and u(−) | −0.1 | −0.1 | agrees |
| S.3 | harmonics: u(+) and u(−) with u(a) | 0 | 0 | agrees |
| S.3 | harmonics: product of u(a) and u(b) | 5.7 | 5.7 | agrees |
| S.3 | bracket of I(ab) and I(cd) | −2903.7039 | −2903.7039 | agrees |
| S.3 | bracket of I(−+) and I(+a) | −25.172434 | −25.172434 | agrees |
| S.3 | bracket of I(−+) and I(−a) | 4.3484421 | 4.3484421 | agrees |
| S.3 | bracket of I(ab) and I(+c) | 778.43712 | 778.43712 | agrees |
| S.3 | bracket of I(ab) and I(−c) | 351.47102 | 351.47102 | agrees |
| S.3 | bracket of I(+a) and I(−b) | −105.30131 | −105.30131 | agrees |
| S.3 | bracket of I(+a) and I(+b) | 0 | 0 | agrees |
| S.3 | bracket of I(−a) and I(−b) | 0 | 0 | agrees |
| 14 | decomposition of D | 1254.1214 | 1254.1214 | agrees |
| S.3 | bracket of D(a) and D(b) | 5636.4 | 5636.4 | agrees |
| S.3 | bracket of D(a) and G(b) | 0 | 0 | agrees |
| S.3 | bracket of G(a) and G(b) | −3.20625 | −3.20625 | agrees |
| S.3 | bracket of the new G(a) and G(b) | 0 | 0 | agrees |
| S.3 | the two forms of the new T(α) | 1615.6753 | 1615.6753 | agrees |
| S.3 | new constraints: T₀ and T₁ | −629.05843 | −629.05843 | agrees |
| S.3 | new constraints: T₁ and T₂ | 1.4431682 | 1.4431682 | agrees |
| S.3 | new constraints: T₁ and T(α) | 1081.8769 | 1081.8769 | agrees |
| S.3 | new constraints: T(α) and T(β) | −12513.766 | −12513.766 | agrees |
| S.3 | new constraints: I(−+) and T(α) | 807.83764 | 807.83764 | agrees |
| S.3 | new constraints: I(+a) and T(α) | 0 | 0 | agrees |
| S.3 | new constraints: I(ab) and T(α) | 0 | 0 | agrees |
| S.3 | new constraints: I(−a) and T(α) | 1575.6631 | −5143.7591 | differs |
| S.3 | new constraints: I(ab) and I(cd) | −15207.289 | −15207.289 | agrees |
| S.3 | new constraints: I(−+) and I(+a) | −25.172434 | −25.172434 | agrees |
| S.3 | new constraints: I(−+) and I(−a) | −495.5748 | −495.5748 | agrees |
| S.3 | new constraints: I(ab) and I(+c) | 778.43712 | 778.43712 | agrees |
| S.3 | new constraints: I(ab) and I(−c) | −9282.1341 | −9282.1341 | agrees |
| S.3 | new constraints: I(+a) and I(−b) | −719.75759 | −719.75759 | agrees |
| S.3 | new constraints: I(−a) and I(−b) | 106684.27 | 106684.27 | agrees |
| 15 | ghost part of T₀ | −6.0584967 | −6.0584967 | agrees |
| 15 | ghost part of T₁ | −17.858252 | −17.858252 | agrees |
| 15 | ghost part of T₂ | 3.2476307 | 3.2476307 | agrees |
| 15 | ghost part of T(α), α = 4 | −7.0570323 | −7.0691714 | differs |
| 15 | ghost part of I(12) | 1.4848039 | 1.4848039 | agrees |
| 15 | ghost part of I(−+) | −9.1556839 | −9.1556839 | agrees |
| 15 | ghost part of I(+1) | 17.035131 | 17.035131 | agrees |
| 15 | ghost part of I(−1) | 34.955646 | 26.621613 | differs |
| 15 | second form of the BRST charge | −611.45444 | −611.45444 | agrees |
| 15 | {Ω, {Ω, z}} = 0, z = x, p | −2718.7078 | 0 | differs |
| 15 | {Ω, {Ω, z}} = 0, z = θ, p(θ), Ψ | −7265.0614 | 0 | differs |
| 15 | {Ω, {Ω, z}} = 0, z = η(0), η(j) | −6503.6792 | 0 | differs |
| 15 | {Ω, {Ω, z}} = 0, z = η(α) | 0 | 0 | agrees |
| 15 | {Ω, {Ω, z}} = 0, z = P(0) | 0 | 0 | agrees |
| 15 | {Ω, {Ω, z}} = 0, z = P(j) | 0 | 0 | agrees |
| 15 | {Ω, {Ω, z}} = 0, z = P(α) | 390.23205 | 0 | differs |
| 15 | {Ω, {Ω, z}} = 0, z = u, v | 0 | 0 | agrees |
| 15 | {Ω, {Ω, z}} = 0, z = the ghosts of I | 0 | 0 | agrees |

## 5. The corrections

The corrections are the same as for N = 1 [5], because the formulas were carried over.

**Two signs.** The Appendix fixes the σ-matrices by σ(μ)σ(ν) + σ(ν)σ(μ) = −2η(μν). So the square of the matrix p is −p² = −T₀. The constraint T is defined as this matrix times D. Then

- {T(α), T(β)} = −2i p(αβ) T₀ δ, where the paper prints +2i,
- p T + D T₀ = 0, where it prints p T − D T₀ = 0.

The printed signs hold for matrices with the opposite sign, +2η(μν). So the two formulas do not fit the paper’s own Appendix. All other brackets do. Nothing later depends on these two signs, because the paper goes on with another constraint, which has a hat there.

**One product of σ-matrices.** For the new constraints, the paper finds a bracket of I(−a) and T(α) that contains

(σ(+) σ(ab) v(−)) Ψ(b) T₀, with σ(ab) = ½(σ(a)σ(b) − σ(b)σ(a)).

The calculation gives the same formula with the full product σ(a)σ(b) in place of σ(ab). The difference is −C(ab), so the printed bracket misses the term

−(2p(+))⁻¹ (σ(+) v(−)) Ψ(a) T₀.

The same expression enters the BRST charge Ω, and from there the ghost parts of T(α) and I(−a). With the product in all these places, every comparison agrees. In particular, {Ω, {Ω, z}} = 0 then holds for all nine groups of variables. With σ(ab) as printed, it fails for x and p, for θ, p(θ) and Ψ, for the ghosts of T₀ and T(j), and for P(α). So the statement of the paper, that the charge is of first rank, is right, but it needs this change.

The current j(ab), which also contains σ(ab), is right as printed.

## 6. More than one supersymmetry

The constraint algebra of this paper has one common set T(j) for all supersymmetries. This is right. The algebra announced earlier had a separate set for each supersymmetry [7], and that violates a Jacobi identity. Lean proves this too. In the BRST charge, the terms for different supersymmetries add up, and no new mixed terms are needed.

## 7. What Lean 4 certifies

**The theorems of superbranes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| slash_square | The signs of the bracket and of the relation follow from the square −p² of the matrix p; Γ² = 0 for p² = 0 |
| sigma_product | σ(a)σ(b) is σ(ab) minus the metric C(ab) |
| lagrangian_forms | The Lagrangian by V is the Lagrangian by the multipliers |
| commuting_sets_fail | (12) violates a Jacobi identity for two different supersymmetries |

**What is assumed.** The brackets with the harmonics, the BRST charge and the variations of the action are checked in PQCF and not in Lean.

## 8. Limitations

- Agreement shows that a formula follows from the constraints and their brackets. The calculation is classical, as the paper is.
- The comparison uses fixed fields with rational coefficients. It is exact for these fields. For all other fields it is strong evidence, not a proof. What is proved for all parameters is listed in the section on Lean.
- The comparison is made for N = 2. The formulas are sums over the supersymmetries, but other values of N were not calculated.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/superbranes.erl examples/lean/certificates/superbranes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9901160 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_9901160_chiral_superbranes/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: two to three minutes here. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/9901160: 104 comparisons; printed form agrees in 95,
         differs in 9; of 20 corrected forms 20 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/9901160
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| supersymmetries | susy = 2: run/2 in superbranes.erl |
| x, p | polynomials of second degree: even/1 and even3/1 in superalg.erl |
| odd fields | first degree, with four generators: odd/2 and odd3/2 in superalg.erl |
| coefficients | integers from −6 to 7, some divided by 2, from the name of the field: rn/1 in superalg.erl |
| harmonics | ten rational rotations and boosts: harmonics/0 in superalg.erl |
| solution (11) | multipliers that depend on σ: string/4 in superbranes.erl |
| action | three variables τ, σ¹, σ², a membrane: lfields/0 in superbranes.erl |
| fields on the equations of motion | shell/0 in superbranes.erl |
| sign of the σ-matrices | sg = 1, the convention of the Appendix: run/2 in superbranes.erl |
| arithmetic | exact, in pq_grass; 400 bits only to compare and print, in bz.erl |
| agreement | relative difference below 1e-30: row in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.3 dependence of T_alpha and T_0
       -2204672.100 0 DIFFERS
       corrected 0 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  superbranes.lean
```

The image takes 15 to 30 minutes to build the first time. The check takes one to two minutes. LEAN_CHECK_SRC is the folder of erlang-lean4; LEAN_CHECK_MEMORY (8g) is the memory limit. Every theorem must be reported as valid, and the last line must say that all certificates are valid. The script writes the verdicts to examples/lean/results/certificates-DATE.txt and overwrites a file of that name. Our output is in comparison/bozhilov/results/lean.txt.

A valid verdict means that Lean accepts the proof of the statement in the file. Whether the statement is the formula of the paper has to be judged by reading it; the comment before each theorem names its equation.

### Versions

**What our run used.**

| program | version |
|---|---|
| PQCF | the change that adds this report, with the kernels pq_grass and pq_mpk |
| Erlang/OTP, Rust | 27, 1.90.0 |
| erlang-lean4 | commit 43fd20e |
| Lean, Mathlib | 4.36.0, commit fc4f59e of Mathlib |
| machine | aarch64, 20 cores, of which at most 10 were used |

The program is in the folder comparison/bozhilov [20]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 10. Conclusion

The Lagrangian part of the paper is right as printed, with all symmetries and both solutions. The Hamiltonian part works for two supersymmetries as it does for one. One antisymmetrised product of σ-matrices has to be replaced by the full product, and then the BRST charge squares to zero and is of first rank. Two signs in the first algebra do not fit the conventions of the Appendix.

## References

[1] P. Bozhilov. D=10 Chiral Tensionless Super p-Branes. Mod.Phys.Lett. A14 (1999) 1335-1347. <https://arxiv.org/abs/hep-th/9901160>

[2] A. Schild. Classical null strings. Phys. Rev. D 16, 1722 (1977). <https://doi.org/10.1103/PhysRevD.16.1722>

[3] A. Karlhede, U. Lindström. The classical bosonic string in the zero tension limit. Class. Quant. Grav. 3, L73 (1986). <https://doi.org/10.1088/0264-9381/3/4/002>

[4] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[5] P. Bozhilov. N=1, D=10 Tensionless Superbranes I. Phys.Lett. B440 (1998) 35-42. <https://arxiv.org/abs/hep-th/9806134>

[6] P. Bozhilov. N=1, D=10 Tensionless Superbranes II. Phys.Lett. B454 (1999) 27-30. <https://arxiv.org/abs/hep-th/9901153>

[7] P. Bozhilov. Tensionless branes and the null string critical dimension. Mod. Phys. Lett. A13, 2571 (1998). <https://arxiv.org/abs/hep-th/9711136>

[8] W. Siegel. Hidden local supersymmetry in the supersymmetric particle action. Phys. Lett. B 128, 397 (1983). <https://doi.org/10.1016/0370-2693(83)90924-3>

[9] E. Sokatchev. Light-cone harmonic superspace and its applications. Phys. Lett. B 169, 209 (1986). <https://doi.org/10.1016/0370-2693(86)90652-0>

[10] E. Sokatchev. Harmonic superparticle. Class. Quant. Grav. 4, 237 (1987). <https://doi.org/10.1088/0264-9381/4/2/007>

[11] E. Nissimov, S. Pacheva. Manifestly super-Poincaré-covariant quantization of the Green-Schwarz superstring. Phys. Lett. B 202, 325 (1988). <https://doi.org/10.1016/0370-2693(88)90479-0>

[12] E. Nissimov, S. Pacheva, S. Solomon. Off-shell superspace D = 10 super-Yang-Mills from a covariantly quantized Green-Schwarz superstring. Nucl. Phys. B 317, 344 (1989). <https://doi.org/10.1016/0550-3213(89)90073-4>

[13] E. S. Fradkin, T. E. Fradkina. Quantization of relativistic systems with boson and fermion first- and second-class constraints. Phys. Lett. B 72, 343 (1978). <https://doi.org/10.1016/0370-2693(78)90135-1>

[14] I. A. Bandos, A. A. Zheltukhin. Null super p-branes: quantum theory in 4-dimensional space-time. Fortschr. Phys. 41, 619 (1993). <https://doi.org/10.1002/prop.19930410703>

[15] P. Saltsidis. Tensionless p-branes with manifest conformal invariance. Phys.Lett. B401 (1997) 21-29. <https://arxiv.org/abs/hep-th/9702081>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

