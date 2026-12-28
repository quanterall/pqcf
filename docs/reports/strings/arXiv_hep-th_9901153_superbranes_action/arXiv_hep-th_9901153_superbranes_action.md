# The action of tensionless superbranes, recalculated and checked with Lean 4: the formulas of hep-th/9901153

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the action, the symmetries and the classical solutions of tensionless superbranes with one supersymmetry in ten dimensions, published by Bozhilov [1]. The calculation in PQCF is exact and uses anticommuting fields and explicit σ-matrices. All 39 formulas compared agree with the paper as printed. They include the equations of motion, the solution for constant multipliers and the solution for a string with any multipliers, the invariance under supersymmetry, diffeomorphisms and κ-transformations, the algebra of two κ-transformations on the equations of motion, and the stress tensor. The central steps are also proved in Lean 4.

**Keywords:** string theory, null branes, supersymmetry, kappa-symmetry, exact solutions, Grassmann algebra, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

When the tension of a string or brane goes to zero, it becomes a null brane [2] [3] [4]. The paper [1] is the second one about null branes with one supersymmetry in ten dimensions. The first one [5] treats the constraints and the BRST charge. This one gives the action, its symmetries, and solutions of the equations of motion.

The action has the form of the one for the bosonic null string and brane [4]. A null superbrane in four dimensions was studied in [6], and other tensionless branes in [7]. The important symmetry is the κ-symmetry, which removes half of the fermions. It was found first for the superparticle [8]. The generalisation to more supersymmetries is in [9], and the bosonic theory in curved backgrounds in [10].

## 2. What is compared

- **Compared**: the equations of motion (2) from the Hamiltonian; the solution for constant multipliers, (3), for a membrane, and the solution for a string with any multipliers, (4); the Lagrangian in both forms, and the constraints that follow from it; supersymmetry, diffeomorphisms, κ-symmetry and the additional λ-symmetry; the equations of motion (7) from the action; the algebra of the κ-transformations; Γ² = 0; and the stress tensor.
- **Not compared**: the statement that the model can be extended to other dimensions.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the printed results. The equations of motion come from the brackets with the Hamiltonian, and those of the Lagrangian from its variation. A solution is put into the equations.

**The calculation is exact and runs in Rust**, in the kernel pq_grass of PQCF [11]. It calculates with polynomials whose coefficients are elements of a Grassmann algebra, that is, with anticommuting numbers, over the complex rational numbers. There are no rounding errors. We added this kernel to PQCF for these papers. Erlang organises the work.

**The fields.** Even fields are polynomials of second degree in the coordinates of the brane. Odd fields are polynomials of first degree, with four anticommuting generators. The coefficients are rational numbers without any pattern. Both sides of an equation are then elements of the algebra. The table shows one number for each side: a fixed linear combination of all coefficients of the element. Two different elements would give the same number only by accident.

**Symmetries.** A symmetry is tested by changing all fields by an infinitesimal amount, a number whose square is zero, and by comparing the Lagrangian before and after. For the diffeomorphisms, the change of L must be a total derivative.

**On the equations of motion.** The commutators of two κ-transformations close only for fields that satisfy the equations of motion. We use an exact solution with nonzero θ and constant V, and check first that it solves the equations.

**Lean 4** [12] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [13] and were checked with lean-check [14].

## 4. Results

All 39 comparisons agree with the paper as printed.

**S.: section without equation numbers. App.: appendix. For zeros, the printed side is the claim. The values are linear combinations of all coefficients. **

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2 | equation of motion of x | −313.83262 | −313.83262 | agrees |
| 2 | equation of motion of p | 407.70729 | 407.70729 | agrees |
| 2 | equation of motion of θ | −59.473151 | −59.473151 | agrees |
| 2 | equation of motion of p(θ) | 3284.5265 | 3284.5265 | agrees |
| 3 | solution for x in its equation | −3216.1955 | −3216.1955 | agrees |
| 3 | solution for p in its equation | 0 | 0 | agrees |
| 3 | solution for θ in its equation | −16.138582 | −16.138582 | agrees |
| 3 | solution for p(θ) in its equation | −2222.6643 | −2222.6643 | agrees |
| 3 | the two forms of the solution for x | 189.4672 | 189.4672 | agrees |
| 4 | solution for x in its equation | 364.97512 | 364.97512 | agrees |
| 4 | solution for p in its equation | −311.48754 | −311.48754 | agrees |
| 4 | solution for θ in its equation | −14.464248 | −14.464248 | agrees |
| 4 | solution for p(θ) in its equation | 4666.1972 | 4666.1972 | agrees |
| S.3 | the Lagrangian density from the Hamiltonian | −12849.356 | −12849.356 | agrees |
| S.3 | the Lagrangian density in terms of V | −12849.356 | −12849.356 | agrees |
| S.3 | μ⁰ gives the constraint T₀ | 4117.426 | 4117.426 | agrees |
| S.3 | μ¹ gives the constraint T₁ | 150.66923 | 150.66923 | agrees |
| S.3 | the momentum of θ from L | 4376.7846 | 4376.7846 | agrees |
| S.3 | D(α) = 0 for this momentum | 0 | 0 | agrees |
| S.3 | supersymmetry: variation of Y₁, contracted | 0 | 0 | agrees |
| S.3 | supersymmetry: variation of L | 0 | 0 | agrees |
| 5 | diffeomorphisms: Y₀Y₁ is a tensor | 20970.367 | 20970.367 | agrees |
| S.3 | diffeomorphisms: variation of L | −33803.144 | −33803.144 | agrees |
| 7 | equation of x: variation of L | 17.162247 | 17.162247 | agrees |
| 7 | equation of θ: variation of L | −40406.053 | −40406.053 | agrees |
| 7 | equation of V: variation of L | −153799.9 | −153799.9 | agrees |
| S.3 | the λ-symmetry: variation of L | 0 | 0 | agrees |
| 8 | stress tensor T(0,1) | −150.66923 | −150.66923 | agrees |
| 8 | stress tensor T(1,1) | 10795.564 | 10795.564 | agrees |
| 8 | trace of the stress tensor, p = 2 | 12849.356 | 12849.356 | agrees |
| 6 | κ-variation of Y₀Y₁ | −67922.705 | −67922.705 | agrees |
| S.3 | κ-variation of L for any variation of V | 2092132.6 | 2092132.6 | agrees |
| 6 | κ-invariance of L | 0 | 0 | agrees |
| 7 | the test solution of the equations of motion | 0 | 0 | agrees |
| S.3 | commutator of two κ-transformations of θ | −107723.83 | −107723.83 | agrees |
| S.3 | commutator of two κ-transformations of x | −5633448.5 | −5633448.5 | agrees |
| S.3 | commutator of two κ-transformations of V | 522968.09 | 522968.09 | agrees |
| S.3 | the square of Γ on the equations of motion | 0 | 0 | agrees |
| 9 | the stress tensor on the equations of motion | 0 | 0 | agrees |

## 5. What the comparison shows

- **The solutions** are right, and the one for the string holds for multipliers that depend on σ.
- **The κ-symmetry** holds for all fields, also for those that do not solve the equations of motion.
- **The algebra** of two κ-transformations closes on the equations of motion, with the parameters printed in the paper. A diffeomorphism and a λ-transformation are needed for x, as the paper states.
- **Half of the fermions**: Γ² = 0 on the equations of motion. So Γ can remove at most half of the components of θ.

## 6. What Lean 4 certifies

**The theorems of superbranes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| slash_square | The signs of the bracket and of the relation follow from the square −p² of the matrix p; Γ² = 0 for p² = 0 |
| lagrangian_forms | The Lagrangian by V is the Lagrangian by the multipliers |

**What is assumed.** The variations of the action are checked in PQCF and not in Lean. In slash_square, the matrices are elements of any ring, so the theorem holds in every dimension.

## 7. Limitations

- Agreement shows that a formula follows from the Hamiltonian or the action of the model. The calculation is classical, as the paper is.
- The comparison uses fixed fields with rational coefficients. It is exact for these fields. For all other fields it is strong evidence, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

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
sh comparison/bozhilov/run.sh hep-th/9901153 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_9901153_superbranes_action/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which four seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/9901153: 39 comparisons; printed form agrees in 39,
         differs in 0; of 0 corrected forms 0 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/9901153
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| x, p | polynomials of second degree: even/1 and even3/1 in superalg.erl |
| odd fields | first degree, with four generators: odd/2 and odd3/2 in superalg.erl |
| coefficients | integers from −6 to 7, some divided by 2, from the name of the field: rn/1 in superalg.erl |
| solution (4) | multipliers that depend on σ: string/4 in superbranes.erl |
| action | three variables τ, σ¹, σ², a membrane: lfields/0 in superbranes.erl |
| fields on the equations of motion | shell/0 in superbranes.erl |
| arithmetic | exact, in pq_grass; 400 bits only to compare and print, in bz.erl |
| agreement | relative difference below 1e-30: row in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. For example (shortened):

```sh
(6) kappa-invariance of L 0 0 agrees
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

The program is in the folder comparison/bozhilov [15]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

Every formula of the paper that we compared is right as printed. This covers the action and its symmetries, the algebra of the κ-transformations, both solutions of the equations of motion, and the stress tensor.

## References

[1] P. Bozhilov. N=1, D=10 Tensionless Superbranes II. Phys.Lett. B454 (1999) 27-30. <https://arxiv.org/abs/hep-th/9901153>

[2] A. Schild. Classical null strings. Phys. Rev. D 16, 1722 (1977). <https://doi.org/10.1103/PhysRevD.16.1722>

[3] A. Karlhede, U. Lindström. The classical bosonic string in the zero tension limit. Class. Quant. Grav. 3, L73 (1986). <https://doi.org/10.1088/0264-9381/3/4/002>

[4] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[5] P. Bozhilov. N=1, D=10 Tensionless Superbranes I. Phys.Lett. B440 (1998) 35-42. <https://arxiv.org/abs/hep-th/9806134>

[6] I. A. Bandos, A. A. Zheltukhin. Null super p-branes: quantum theory in 4-dimensional space-time. Fortschr. Phys. 41, 619 (1993). <https://doi.org/10.1002/prop.19930410703>

[7] P. Saltsidis. Tensionless p-branes with manifest conformal invariance. Phys.Lett. B401 (1997) 21-29. <https://arxiv.org/abs/hep-th/9702081>

[8] W. Siegel. Hidden local supersymmetry in the supersymmetric particle action. Phys. Lett. B 128, 397 (1983). <https://doi.org/10.1016/0370-2693(83)90924-3>

[9] P. Bozhilov. D=10 Chiral Tensionless Super p-Branes. Mod.Phys.Lett. A14 (1999) 1335-1347. <https://arxiv.org/abs/hep-th/9901160>

[10] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[11] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[12] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[13] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[14] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[15] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

