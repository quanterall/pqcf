# Semiclassical 3-point function in Euclidean AdS₃, recalculated and checked with Lean 4: the formulas of arXiv:1204.1322

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the classical limit of the three-point function in the Euclidean AdS₃ model, derived by Bozhilov, Furlan, Petkova and Stanishkov from the Knizhnik-Zamolodchikov equation [1]. The reference values are computed in PQCF from the action, from the Ward identities, and from the integral for Υ. Of 53 formulas compared, 49 agree with the paper, among them the solutions, their normalisation, the action with sources and the final constant. The other four are side formulas: the limit of Υ lacks a term that cancels later, a factor belongs in the denominator, and two components have the opposite sign. The central steps are also proved in Lean 4.

**Keywords:** AdS/CFT, WZW model, Liouville theory, Knizhnik-Zamolodchikov equation, three-point functions, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Three-point functions of three heavy operators need classical solutions with three sources on the worldsheet. For AdS₂, they were found with integrability [7] [8], and with further light states in [9] [10].

The paper [1] takes a model in which the quantum answer is known: strings on Euclidean AdS₃, the WZW model of SL(2, C)/SU(2) [11] [12] [13]. Its structure constants are close to those of Liouville theory [14] [15]. The authors solve the classical Knizhnik-Zamolodchikov (KZ) equation with three sources, compute the action of the solution, and find the classical limit of the quantum constant. The method is that of [15].

## 2. What is compared

- **Compared**: in Section 2, the group element, the action, the equations of motion, the currents, the dimensions, and the limits of the quantum constant for heavy and light charges; in Section 3, the energy-momentum tensor, the KZ equation, its matrix forms, both solutions with their contour integrals, the constant N², the group element of the solution and its equations of motion, the behaviour at the source, the action, and the 3-point function.
- **Not checked**: the first line of (2.10), which is quoted from [12], the constant N(L) of Liouville theory in (3.15), and the comparison with the result for AdS₂ in the last section.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. For Section 2, the fields are polynomials in z and z*. The currents and the metric follow from the group element by matrix products, and the equations of motion by variation of the action. For the KZ equation, the residue of the current at each source is a 2 × 2 matrix. The Ward identities fix it up to a sign, and the source term of the action fixes the sign. N² follows from the connection formulas of the hypergeometric function: the solution must be single-valued around w = 1.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**Independent variables.** A star is the complex conjugate. The equations hold for independent z and z*. All variables are therefore real numbers, with different values for z and z* in the equations of motion.

**The special functions.** log Υ is computed from its integral, after the substitution t = 2bu, with the term in log b split off. This works down to b = 2⁻³⁰. F(η) is the integral (2.12), with log Γ from the series of Stirling in the integrand. Both integrals run at 240 bits.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

49 of the 53 comparisons agree with the paper as printed. The corrected forms of the other four agree.

**S.: section without equation numbers. The three rows “the solution” for (2.4) check that (3.18) solves the equations of motion. ∂ and ∂* are the derivatives by z and z*.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.2 | group element, component 11 | 0.90796765 | 0.90796765 | agrees |
| 2.2 | group element, component 12 | 1.4379256 | 1.4379256 | agrees |
| S.2 | metric ds² | 0.90469974 | 0.90469974 | agrees |
| 2.4 | variation of φ in the action (2.3), over 2 | 1.1804301 | 1.1804301 | agrees |
| 2.4 | variation of γ* in the action (2.3) | 1.2231608 | 1.2231608 | agrees |
| 2.5 | current J/k, component 11 | −1.5565184 | −1.5565184 | agrees |
| 2.5 | current J/k, component 12 | 2.0415975 | 2.0415975 | agrees |
| 2.5 | current J/k, component 21 | −0.74355983 | −0.74355983 | agrees |
| 2.5 | current J/k, component 22 | 1.5565184 | 1.5565184 | agrees |
| 2.7 | V by φ and γ | 0.56390167 | 0.56390167 | agrees |
| 2.9 | Sugawara dimension by α | −0.4725 | −0.4725 | agrees |
| 2.9 | Sugawara dimension by the Liouville dimension | −0.4725 | −0.4725 | agrees |
| 2.11 | b² times the dimension for heavy charges | −0.09 | −0.09 | agrees |
| S.3 | dimensions in the fusion to j + 1/2 | −0.3 | −0.3 | agrees |
| S.3 | dimensions in the fusion to j - 1/2 | 0.3 | 0.3 | agrees |
| 3.3 | h, the limit of b²α(Q − α) | 0.21 | 0.21 | agrees |
| 2.12 | b² log Υ(η/b) at b = 2⁻³⁰ | −0.080934409 | 0.75084221 | differs |
| S.3 | F(0) = F(1) | −0.68850117 | −0.68850117 | agrees |
| 2.13 | -b² log C at b = 2⁻³⁰ | 0.44157534 | 0.44157534 | agrees |
| 2.10 | log(C/C(L)): second difference in α₁₂₃ | 0.26632099 | −0.26632099 | differs |
| 2.14 | Υ(bσ)/Υ(b) at b = 2⁻¹⁵ | 880683.14 | 880683.16 | agrees |
| 3.2 | energy-momentum tensor by w | 0.12130397 | 0.12130397 | agrees |
| 3.8 | KZ equation: dG/dw | 1.4312867 | 1.4312867 | agrees |
| 3.10 | matrix equation: dG₀/dw | 0.70021301 | 0.70021301 | agrees |
| 3.10 | matrix equation: dG₂/dw | −0.89981525 | −0.89981525 | agrees |
| 3.11 | after the gauge transformation: dG₀/dw | 0.70021301 | 0.70021301 | agrees |
| 3.11 | after the gauge transformation: dG₂/dw | −44.491308 | −44.491308 | agrees |
| 3.14 | G⁺ in the KZ equation: dG/dw | 0.98256662 | 0.98256662 | agrees |
| 3.14 | G⁻ in the KZ equation: dG/dw | −1.4550185 | −1.4550185 | agrees |
| 3.4 | the first component of G⁺: second derivative | −4.0852405 | −4.0852405 | agrees |
| 3.4 | the first component of G⁻: second derivative | −0.65498678 | −0.65498678 | agrees |
| 3.14 | G⁺ as a contour integral | 0.55309336 | 0.55309336 | agrees |
| 3.14 | G⁻ as a contour integral | 0.12609239 | 0.12609239 | agrees |
| 3.15 | N², from the monodromy at w = 1 | 1.4804287 | 1.4804287 | agrees |
| 3.16 | V by ψ₁ and ψ₂ | 1.1218914 | 1.1218914 | agrees |
| 3.21 | determinant of h | 1 | 1 | agrees |
| 3.18 | exp(−φ) + / γ / ² exp φ | 0.90647278 | 0.90647278 | agrees |
| 3.19 | component 12 of g = h h⁺ | −0.76730988 | 0.76730988 | differs |
| 2.4 | the solution: ∂∂*φ | 0.35520692 | 0.35520692 | agrees |
| 2.4 | the solution: ∂∂*γ | 0.45682765 | 0.45682765 | agrees |
| 2.4 | the solution: ∂∂*γ* | 0.15573351 | 0.15573351 | agrees |
| 3.19 | component 21 of g = h h⁺ | −1.2470294 | 1.2470294 | differs |
| 3.22 | u₁⁺ near z₁ | 7.9406089e−10 | 7.9406089e−10 | agrees |
| 3.23 | (x − x₁) u₂⁺ near z₁ | −2.6202503e−40 | −2.6202503e−40 | agrees |
| 3.24 | (x − x₁) u₂⁻ near z₁ | 9.934514e−22 | 9.934514e−22 | agrees |
| 3.25 | u₁⁻ near z₁ | −4.3244241e−22 | −4.3244241e−22 | agrees |
| 3.26 | log / ψ₁⁺ / ² near z₁ | −41.907722 | −41.907722 | agrees |
| 3.28 | 2φ near z₁ | 83.815444 | 83.815444 | agrees |
| 3.30 | X₁, minus the derivative of the action | 0.63778221 | 0.63778221 | agrees |
| 3.30 | X₂, minus the derivative of the action | 1.13093 | 1.13093 | agrees |
| 3.30 | X₃, minus the derivative of the action | −0.47546041 | −0.47546041 | agrees |
| 3.33 | log of the 3-point function, times −b² | 0.40403304 | 0.40403304 | agrees |
| S.3 | log of the constant for η₁₂₃ = 1 | 0 | 0 | agrees |

## 5. The corrections

None of them changes the result of the paper, the constant (2.13) and the 3-point function (3.33).

**The limit of Υ.** (2.12) leaves out a term that grows with 1/b:

b² log Υ(η/b) → F(η) − (η − 1/2)² log b.

It is known from [15]. In the constant (2.13), these terms cancel, as Lean shows. (2.13) is right.

**The relation with Liouville theory.** In the second form of (2.10), the factor γ((α₁₂₃ − Q)/b) must be in the denominator:

C ∼ C(L)(α₁, α₂, α₃)/γ((α₁₂₃ − Q)/b).

This follows from Υ(x + 1/b) = γ(x/b) b^(2x/b − 1) Υ(x), with x = α₁₂₃ − Q. The two forms agree up to a constant and a factor that is exponential in α₁₂₃. The second difference of the logarithm removes both.

**The factorisation.** (3.18) gives γ exp φ = −(u₁⁺u*₂⁺ + u₁⁻u*₂⁻). By (2.2), this is the component 12 of g. The product h h⁺ in (3.19) has the opposite sign. It becomes right if the second row of h is −u₂. Its determinant is then −1, which does not matter for (3.20).

**A remark on (3.18).** The functions u are taken at x = x₁ there. The V of (3.12) and the V built from (3.18) by (2.7) agree only to leading order at x₁, as the paper says. Both group elements solve the equations of motion, because they differ by a constant matrix of SL(2).

## 6. What Lean 4 certifies

**The theorems of wzw_strings.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| wronskian_constant | det h is constant, because the KZ matrix is traceless |
| liouville_reduction | G₀ satisfies the Liouville equation with T(w) of (3.2) |
| residue_square | The current at a source has the eigenvalues ±η |
| group_determinant | The components (3.18) form a matrix of determinant 1 |
| factorisation_sign | (3.19) agrees with (3.18) after a change of sign in h |
| log_b_cancels | The terms with log b that (2.12) leaves out cancel in (2.13) |

**What is assumed.** The formulas for hypergeometric functions, the residues of the current and the variation of the action are checked numerically and not in Lean.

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
ls comparison/bozhilov/wzw.erl examples/lean/certificates/wzw_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1204.1322 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1204.1322_three_point_AdS3/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about 15 seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1204.1322: 53 comparisons; printed form agrees in 49,
         differs in 4; of 4 corrected forms 4 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1204.1322
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| charges | η₁, η₂, η₃ = 3/10, 1/4, 1/3: eta/0 |
| sources | z₁, z₂, z₃ = 7/3, 6/5, 1/4; x₁, x₂, x₃ = 9/4, 7/5, 1/3: zs/0, xs/0 |
| point | z = 16/5, x = 14/5: z0/0, x0/0; w* = 2/5 in group/1 |
| quantum constant | b = 2⁻³⁰ for the limits; b = 4/5 for the relation with Liouville theory; ν = 7/5: quantum/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.12) b^2 log Upsilon(eta/b) at b = 2^-30
       -0.08093440899 0.7508422077 DIFFERS
       corrected 0.7508422077 agrees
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

## 9. Conclusion

The derivation is right in all steps that we compared: the solution of the KZ equation, its normalisation, the action with sources and the resulting constant. The four differences are in side formulas.

## References

[1] P. Bozhilov, P. Furlan, V. B. Petkova, M. Stanishkov. On the semiclassical 3-point function in AdS₃ (2012). <https://arxiv.org/abs/1204.1322>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] R. A. Janik, A. Wereszczynski. Correlation functions of three heavy operators - the AdS contribution (2011). <https://arxiv.org/abs/1109.6262>

[8] Y. Kazama, S. Komatsu. On holographic three point functions for GKP strings from integrability. JHEP 1201 (2012) 110. <https://arxiv.org/abs/1110.3949>

[9] T. Klose, T. McLoughlin. A light-cone approach to three-point functions in AdS₅ × S⁵ (2011). <https://arxiv.org/abs/1106.0495>

[10] E. I. Buchbinder, A. A. Tseytlin. Semiclassical correlators of three states with large S⁵ charges in string theory in AdS₅ × S⁵. Phys.Rev.D 85: 026001, 2012. <https://arxiv.org/abs/1110.5621>

[11] K. Gawedzki. Non-Compact WZW Conformal Field Theories (1991). <https://arxiv.org/abs/hep-th/9110076>

[12] J. Teschner. On structure constants and fusion rules in the SL(2,C)/SU(2) WZNW model. Nucl.Phys. B546 (1999) 390-422. <https://arxiv.org/abs/hep-th/9712256>

[13] J. Teschner. Operator product expansion and factorization in the H₃⁺ WZNW model. Nucl.Phys. B571 (2000) 555-582. <https://arxiv.org/abs/hep-th/9906215>

[14] H. Dorn, H. J. Otto. Two and three-point functions in Liouville theory. Nucl.Phys. B429 (1994) 375-388. <https://arxiv.org/abs/hep-th/9403141>

[15] A. B. Zamolodchikov, Al. B. Zamolodchikov. Structure Constants and Conformal Bootstrap in Liouville Field Theory. Nucl. Phys. B477, 577 (1996). <https://arxiv.org/abs/hep-th/9506136>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

