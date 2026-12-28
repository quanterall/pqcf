# Tensionless branes and the critical dimension of the null string, recalculated and checked with Lean 4: the formulas of hep-th/9711136

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the quantisation of tensionless branes published by Bozhilov [1]. The Poisson brackets are computed exactly in PQCF, with anticommuting ghost fields, and the central terms from the two-point functions of the vacuum. Of 58 formulas compared, 54 agree with the paper, among them the BRST charge, the solution of the equations of motion and the algebra of the Fourier modes. The critical dimension 26 of the null string and the number 25 + p for a subalgebra are confirmed, and so is the result that the full algebra of a brane allows no such term. With the vacuum as printed, the central terms and one constant have the opposite sign; exchanging the two vacuum states repairs this. The algebra proposed for several supersymmetries violates a Jacobi identity. The central steps are also proved in Lean 4.

**Keywords:** string theory, null strings, null branes, BRST quantisation, critical dimension, central extension, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

When the tension of a string or brane goes to zero, it becomes a null brane [2] [3] [4]. At the time of the paper, tensionless strings were studied in many places, for example in [5], [6] and [7]. An old question is whether the null string has a critical dimension, like the 26 dimensions of the ordinary bosonic string. Some authors found none [8] [4], and others found 26 [9]. The limit of zero tension of the quantum algebra gives none [10] [11].

The paper [1] answers that this depends on the ordering of the operators. It starts from a brane model with second class constraints [12], adds one coordinate, and obtains the algebra of the null brane. It constructs the BRST charge [13], solves the equations of motion, and quantises the Fourier modes. Two orderings give 26 dimensions for the string, but they cannot be used for branes with p > 1. The other two give no critical dimension for any p, a view shared with [14]. The author prefers these two. At the end there is an algebra for supersymmetric null branes, which is the start of [15].

## 2. What is compared

- **Compared**: the brackets of the constraints ψ and φ; the consistency conditions; the BRST charge, the constraints with ghosts, and the parts of the Lagrangian with the multipliers; the solution (5) and the charges on it; the modes (8) and their brackets (9); the central terms for three orderings; the critical dimensions; the central extensions of the Appendix; and one Jacobi identity of the algebra (12).
- **Not compared**: Weyl ordering, for which the paper gives no formula, and the gauge fixing part of the Lagrangian.
- **Definitions**: a, b number the directions along the brane, and n, m are the vectors of the mode numbers.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the printed results. The Poisson brackets are computed from the definition: the constraints are functionals of the fields, and the bracket is a sum of products of their functional derivatives, with the signs for odd variables.

**The calculation is exact and runs in Rust**, in the kernel pq_grass of PQCF [16]. It calculates with polynomials whose coefficients are elements of a Grassmann algebra, that is, with anticommuting numbers, over the complex rational numbers. There are no rounding errors. We added this kernel to PQCF for these papers. Erlang organises the work.

**The fields.** Even fields are polynomials of second degree in the coordinates of the brane. Odd fields are polynomials of first degree, with four anticommuting generators. The coefficients are rational numbers without any pattern. Both sides of an equation are then elements of the algebra. The table shows one number for each side: a fixed linear combination of all coefficients of the element. Two different elements would give the same number only by accident.

**Central terms.** The commutator of two operators like D(n) is computed from the two-point functions of the vacuum. For the modes D(n) and D(−n), only finitely many terms are not zero, so the central term is a finite sum of integers. The normal ordered form of D(0) defines the constant.

**Central extensions.** The Jacobi identities are linear equations for the possible central terms. We write them for all modes in a box, and count the independent solutions. This is linear algebra over the integers modulo a prime, in Erlang.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

54 of the 58 comparisons agree with the paper as printed. Three others have a corrected form that agrees. The last one is a property of the algebra (12).

**S.: section without equation numbers. App.: appendix. For zeros, the printed side is the claim. The values are linear combinations of all coefficients. In the rows with central terms and dimensions, the values are the quantities themselves.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.2 | bracket of ψ₀ and ψ₁ | −24.825 | −24.825 | agrees |
| S.2 | bracket of ψ₁ and ψ₂ | 1.2375 | 1.2375 | agrees |
| S.2 | ψ₀ is conserved for ∂λ⁰ = 0, ∂(a)λ(a) = 0 | 12.5 | 12.5 | agrees |
| 3 | bracket of φ₀ and φ₁ | −30.975 | −30.975 | agrees |
| 3 | bracket of φ₁ and φ₂ | −2.4375 | −2.4375 | agrees |
| S.2 | {Q, {Q, z}} = 0, z = x, p | 0 | 0 | agrees |
| S.2 | {Q, {Q, z}} = 0, z = η | 0 | 0 | agrees |
| S.2 | {Q, {Q, z}} = 0, z = P | 0 | 0 | agrees |
| S.2 | total constraint φ₀ | −1.4834967 | −1.4834967 | agrees |
| S.2 | total constraint φ₁ | −18.008252 | −18.008252 | agrees |
| S.2 | total constraint φ₂ | 4.3726307 | 4.3726307 | agrees |
| S.2 | Lagrangian density L from the Hamiltonian | 4.5796875 | 4.5796875 | agrees |
| S.2 | ghost Lagrangian: the coefficient of μ⁰ | −6.0584967 | −6.0584967 | agrees |
| S.2 | ghost Lagrangian: the coefficient of μ¹ | −17.433252 | −17.433252 | agrees |
| S.2 | ghost Lagrangian: the coefficient of μ² | 3.8976307 | 3.8976307 | agrees |
| 5 | equation of motion of x | −18.9 | −18.9 | agrees |
| 5 | equation of motion of p | 3.4 | 3.4 | agrees |
| 5 | equation of motion of η⁰ | −3.1158009 | −3.1158009 | agrees |
| 5 | equation of motion of P₀ | −53.894661 | −53.894661 | agrees |
| 5 | equation of motion of η(a) | −45.843434 | −45.843434 | agrees |
| 5 | equation of motion of P(a) | 14.550415 | 14.550415 | agrees |
| S.2 | φ₀ total, on the solution | −1.4834967 | −1.4834967 | agrees |
| S.2 | φ₁ total, on the solution | −18.008252 | −18.008252 | agrees |
| S.2 | φ₂ total, on the solution | 4.3726307 | 4.3726307 | agrees |
| 8 | modes of φ₀ total, n = (1, 0) | −32.865476 | −32.865476 | agrees |
| 8 | modes of φ₁ total, n = (1, -1) | 10.180195 | 10.180195 | agrees |
| 8 | modes of φ₂ total, n = (1, 0) | −17.285119 | −17.285119 | agrees |
| 9 | bracket of C(n) and C(m) | 0 | 0 | agrees |
| 9 | bracket of C(n) and D₁(m), m = -n | −10.888971 | −10.888971 | agrees |
| 9 | bracket of C(n) and D₂(m) | 29.18219 | 29.18219 | agrees |
| 9 | bracket of D₁(n) and D₁(m), m = -n | −13.599673 | −13.599673 | agrees |
| 9 | bracket of D₁(n) and D₂(m), m = (-1, 1) | 4.5006536 | 4.5006536 | agrees |
| S.3 | central term of the matter part, D = 7, n = 5 | 140 | −140 | differs |
| S.3 | the same with &lt;0 / and / 0> exchanged | 140 | 140 | agrees |
| S.3 | central term of the ghost part, n = 5 | −540 | 540 | differs |
| S.3 | the same with &lt;0 / and / 0> exchanged | −540 | −540 | agrees |
| S.3 | ghost part: the other choice for the zero modes | −116 | −116 | agrees |
| S.3 | {D(n), D(m)}: central term, / 0> and &lt;0 / exchanged | −394 | −394 | agrees |
| S.3 | {C(n), D(m)}: central term of the shift α | 4.2857143 | 4.2857143 | agrees |
| S.3 | critical dimension of the null string, p = 1 | 26 | 26 | agrees |
| S.3 | β for D = 26, / 0> as printed | 2 | −2 | differs |
| S.3 | β for D = 26, / 0> and &lt;0 / exchanged | 2 | 2 | agrees |
| S.3 | critical dimension in a subalgebra, p = 2 | 27 | 27 | agrees |
| S.3 | critical dimension in a subalgebra, p = 3 | 28 | 28 | agrees |
| S.3 | normal ordering: central term, matter | 0 | 0 | agrees |
| S.3 | normal ordering: central term, ghosts | 0 | 0 | agrees |
| S.3 | particle-like ordering: central term, matter | 0 | 0 | agrees |
| S.3 | particle-like ordering: central term, ghosts | 0 | 0 | agrees |
| App. | p = 1: independent central terms of {B(n), B(m)} | 2 | 2 | agrees |
| App. | p = 1: independent central terms of {A(n), B(m)} | 2 | 2 | agrees |
| App. | p = 2: independent central terms of {B, B} | 2 | 2 | agrees |
| App. | p = 2: independent central terms of {A, B} | 1 | 1 | agrees |
| App. | d(ab) in the Jacobi identity, p = 2 | 0 | 0 | agrees |
| App. | d(a) in the Jacobi identity, p = 2 | 0 | 0 | agrees |
| App. | subalgebra a = 1: {B, B} in the Jacobi identity | 0 | 0 | agrees |
| App. | subalgebra a = 2: {A, B} in the Jacobi identity | 0 | 0 | agrees |
| 12 | Jacobi identity of T₁(A), T₂(B), T₀, A ≠ B | 0 | −0.85 | differs |
| 12 | the same for one common set T(a) | −0.85 | −0.85 | agrees |

## 5. The vacuum and the signs

For the string, the paper defines the vacuum by p(−n)|0> = 0 and &lt;0|p(n) = 0 for n > 0. With this vacuum and the generators (8), the central terms are

- **matter**: −(D/6)(n² − 1)n, and not +(D/6)(n² − 1)n,
- **ghosts**: +(1/3)(13n² − 1)n, and not −(1/3)(13n² − 1)n.

Both have the opposite sign. The conclusion D = 26 stays, because only the relative sign matters. But the constant β must then be −2 and not 2.

There is a simple reading that makes everything right. If |0> and &lt;0| are exchanged, so that the modes with n > 0 annihilate |0>, then both central terms and β = 2 are as printed. This is the usual convention for strings, and probably what was meant.

## 6. The critical dimension

The results of the paper are confirmed:

- **String-like ordering, p = 1**: D = 26, and the zero modes give β.
- **One subalgebra, p > 1**: the ghosts of the other directions change the number to D = 25 + p. We checked p = 2 and 3. The same number is known for branes with tension [20].
- **Normal and particle-like ordering**: no central term, for matter and ghosts.
- **The full algebra, p = 2**: there are two independent central terms for the brackets of the D, and one for C with D. These are the trivial ones, which can be removed by a shift of the generators. For p = 1, there are two of each kind, and one of them is the term with n³.

So a term with n³ cannot exist for p = 2. Lean proves this from two Jacobi identities.

## 7. The supersymmetric algebra

The algebra (12) has a set of constraints T(a) for each supersymmetry A, but only one T₀. It says that T₁(A) and T₂(B) commute for A ≠ B. But both act on the same T₀, by derivatives in different directions together with the terms from the density. These two actions do not commute. So the Jacobi identity for T₁(A), T₂(B) and T₀ fails. It holds if there is one common set T(a) for all supersymmetries. This is also what the later paper with N supersymmetries uses [21]. The text after (12) calls this algebra naive and says that more generators are needed. For one supersymmetry, there is no problem.

## 8. What Lean 4 certifies

**The theorems of superbranes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| matter_sum | The matter part of the central term is D(n³ − n)/6, a finite sum |
| ghost_sum | The ghost part is (13n³ − n)/3, with the opposite sign |
| critical_dimension | (D − 26)n³ + (12β − D + 2)n = 0 for all n only for D = 26, β = 2 |
| printed_vacuum | With the vacuum as printed: D = 26, β = −2 |
| cocycle_string | For p = 1, a term sn³ + tn satisfies the Jacobi identity |
| no_cubic_term | For p = 2, the Jacobi identities exclude a term n³ |
| commuting_sets_fail | (12) violates a Jacobi identity for two different supersymmetries |

**What is assumed.** The brackets of the modes and the BRST charge are checked in PQCF and not in Lean. The two-point functions that lead to the sums are put in as the definition of the sums.

## 9. Limitations

- Agreement shows that a formula follows from the constraints, their brackets and the chosen vacuum. We do not judge which ordering is the right one for the null string.
- The comparison uses fixed fields with rational coefficients. It is exact for these fields. For all other fields it is strong evidence, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 10. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/nullquant.erl examples/lean/certificates/superbranes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9711136 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_9711136_null_string_dimension/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/9711136: 58 comparisons; printed form agrees in 54,
         differs in 4; of 3 corrected forms 3 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/9711136
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| dimensions | five coordinates, two directions along the brane; T² = 9/4 |
| x, p | polynomials of second degree: even/1 and even3/1 in superalg.erl |
| odd fields | first degree, with four generators: odd/2 and odd3/2 in superalg.erl |
| coefficients | integers from −6 to 7, some divided by 2, from the name of the field: rn/1 in superalg.erl |
| modes | five vectors k in a box from −2 to 2: mfields/0; (2π)² is replaced by 13/2: tp/0 |
| central terms | n = 5 and D = 7; n = 3 for the other choice of zero modes: central/1 |
| Jacobi identities | modes from −7 to 7 for p = 1, from −2 to 2 for p = 2: extensions/1 |
| arithmetic | exact, in pq_grass; 400 bits only to compare and print, in bz.erl |
| agreement | relative difference below 1e-30: row in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.3 central term of the matter part, D = 7, n = 5
       140.0000000 -140.0000000 DIFFERS
       corrected -140.0000000 agrees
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

The program is in the folder comparison/bozhilov [22]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 11. Conclusion

The classical part of the paper is right, and so is its main result: the critical dimension 26 of the null string depends on the ordering, and no ordering can give a critical dimension for the full algebra of a brane. The printed vacuum does not fit the printed signs of the central terms, and exchanging the two vacuum states repairs this. The algebra proposed for more than one supersymmetry needs a common set of constraints T(a).

## References

[1] P. Bozhilov. Tensionless branes and the null string critical dimension. Mod. Phys. Lett. A13, 2571 (1998). <https://arxiv.org/abs/hep-th/9711136>

[2] A. Schild. Classical null strings. Phys. Rev. D 16, 1722 (1977). <https://doi.org/10.1103/PhysRevD.16.1722>

[3] A. Karlhede, U. Lindström. The classical bosonic string in the zero tension limit. Class. Quant. Grav. 3, L73 (1986). <https://doi.org/10.1088/0264-9381/3/4/002>

[4] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[5] O. J. Ganor, A. Hanany. Small E_8 Instantons and Tensionless Non-critical Strings. Nucl.Phys. B474 (1996) 122-140. <https://arxiv.org/abs/hep-th/9602120>

[6] A. Hanany, I. R. Klebanov. On Tensionless Strings in 3+1 Dimensions. Nucl.Phys. B482 (1996) 105-118. <https://arxiv.org/abs/hep-th/9606136>

[7] B. Jensen, U. Lindström. Classical Interactions for Tensionless Strings. Phys.Lett. B398 (1997) 83-87. <https://arxiv.org/abs/hep-th/9612213>

[8] F. Lizzi, B. Rai, G. Sparano, A. Srivastava. Quantization of the null string and absence of critical dimensions. Phys. Lett. B 182, 326 (1986). <https://doi.org/10.1016/0370-2693(86)90101-2>

[9] J. Gamboa, C. Ramírez, M. Ruiz-Altaba. Quantum null (super)strings. Phys. Lett. B 225, 335 (1989). <https://doi.org/10.1016/0370-2693(89)90578-9>

[10] F. Lizzi. The Zero Tension Limit of The Virasoro Algebra and the Central Extension. Mod.Phys.Lett. A9 (1994) 1495-1500. <https://arxiv.org/abs/hep-th/9404148>

[11] A. Nicolaidis, J. E. Paschalis, P. I. Porfyriadis. String Tension and the Generation of the Conformal Anomaly. Phys.Rev. D58 (1998) 047901. <https://arxiv.org/abs/hep-th/9702185>

[12] P. Bozhilov, M. Stoilov. Critical dimension for a restricted bosonic string. Phys. Lett. B 293, 335 (1992). <https://doi.org/10.1016/0370-2693(92)90892-8>

[13] E. S. Fradkin, G. A. Vilkovisky. Quantization of relativistic systems with constraints. Phys. Lett. B 55, 224 (1975). <https://doi.org/10.1016/0370-2693(75)90448-7>

[14] P. Saltsidis. Tensionless p-branes with manifest conformal invariance. Phys.Lett. B401 (1997) 21-29. <https://arxiv.org/abs/hep-th/9702081>

[15] P. Bozhilov. N=1, D=10 Tensionless Superbranes I. Phys.Lett. B440 (1998) 35-42. <https://arxiv.org/abs/hep-th/9806134>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] U. Marquard, M. Scholl. Conditions of the embedding space of p-branes from their constraint algebras. Phys. Lett. B 209, 434 (1988). <https://doi.org/10.1016/0370-2693(88)91169-0>

[21] P. Bozhilov. D=10 Chiral Tensionless Super p-Branes. Mod.Phys.Lett. A14 (1999) 1335-1347. <https://arxiv.org/abs/hep-th/9901160>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

