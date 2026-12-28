# String solutions in AdS₃ × S³ × S³ × S¹ with a B-field, recalculated and checked with Lean 4: the formulas of arXiv:1611.00041

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the string solutions in AdS₃ × S³ × S³ × S¹ with a B-field published by Bozhilov [1]. Most formulas agree with reference values computed in PQCF at more than 390 bits; seven need corrections, among them the angular momenta expressed by Lauricella functions. There is also a problem with the starting point. The B-field, taken over from another paper, contains a misprint: two denominators have cos ϕ and sin ϕ in place of their squares. With the printed field, the three-form flux on each sphere is not proportional to the volume form, so that the background does not solve the field equations. With the correct field the equation on the spheres is a cubic, the solutions are elliptic, and Lauricella functions are not needed. Lean 4 proves this and the corrected polynomial of degree ten.

**Keywords:** AdS/CFT, giant magnons, strings, finite-size corrections, PQCF, Rust, Lean 4, reproduction, AdS3/CFT2, NS-NS flux, Lauricella functions

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical strings with large charges describe operators of the dual field theory at strong coupling. Giant magnons [5], with one or two angular momenta [6], are dual to excitations of a spin chain. Strings on AdS₃ × S³ × S³ × S¹ have been studied because the theory is believed to be integrable [7] [8]; a review is [9]. The radii of the two spheres depend on an angle ϕ [10]. The paper [1] takes the metric and the B-field from [11] and solves the string equations for the ansatz used before for AdS₃ × S³ × T⁴ [12]. It expresses the solution on the spheres by Lauricella’s hypergeometric functions of up to 15 variables, and explains this by the form of the B-field. Oscillating strings on related backgrounds are in [13]; semiclassical strings in general in [14].

## 2. What is compared

- **Compared**: the B-field (2.16), against the condition that its flux is proportional to the volume form of each sphere; the potentials (4.5) to (4.7); on AdS₃, the roots, coordinates, energy and spin; on the spheres, the first integrals (4.22) and (4.23), the densities (5.3) to (5.6), the eleven coefficients of the polynomial in the appendix, the solutions (4.20), (4.24), (4.25), and the angular momenta (5.9) and (5.10).
- **By hand**: the formulas with Lauricella functions have too many parameters for our program to read. They were copied by hand from the paper.
- **Not checked**: U₁ in (4.4) by itself. Its consequences for AdS₃ are checked.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [15] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The Lauricella functions** are evaluated by their integral representation, (4.19). The product over the roots of the polynomial is computed from the polynomial itself, so that the complex roots are not needed.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

With the B-field as printed, 27 of the 36 comparisons agree with the paper. Two of the other nine concern the B-field itself. The remaining seven are corrected in the section after it.

**sin ϕ = 3/5, q = 1/5, α = 1, β = −3/10; on the spheres Λ₁ = 9/10, Λ₂ = 3/10, C₁ = 2/5, C₂ = 1/10; γ = cos²(θ/2).**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.16 | H/volume on S³+, γ = 4/5; required: 2 q cos(ϕ) | 0.25339236 | 0.32 | differs |
| 2.16 | H/volume on S³-, γ = 4/5; required: 2 q sin(ϕ) | 0.09792 | 0.24 | differs |
| 4.5 | U₂ on S³+, γ = 4/5 | 0.60618936 | 0.60618936 | agrees |
| 4.6 | U₃ on S³-, γ = 4/5 | 0.93868364 | 0.93868364 | agrees |
| 4.7 | U₄ | 0.2 | 0.10989011 | differs |
| 4.22 | φ₁-', γ = 4/5 | −0.1007833 | −0.1007833 | agrees |
| 4.23 | φ₂-', γ = 4/5 | 0.28476368 | 0.28476368 | agrees |
| 5.3 | J₁+ density, γ = 4/5 | 0.95044274 | 0.95044274 | agrees |
| 5.4 | J₂+ density, γ = 4/5 | 0.083582496 | 0.083582496 | agrees |
| 5.5 | J₁- density, γ = 4/5 | 1.7325784 | 1.7325784 | agrees |
| 5.6 | J₂- density, γ = 4/5 | 0.24246939 | 0.24246939 | agrees |
| 4.11 | AdS³: yp + ym + yn | 2.4720982 | 2.4720982 | agrees |
| 4.11 | AdS³: sum of products of two roots | −3.4309896 | −3.4309896 | agrees |
| 4.11 | AdS³: yp ym yn | −0.041852679 | −0.041852679 | agrees |
| 4.13 | t from yp to ym | −0.4841028 | −0.4841028 | agrees |
| 4.14 | phi from yp to ym | 0.95810798 | 0.95810798 | agrees |
| 5.7 | E | 3.6203658 | 3.6203658 | agrees |
| 5.8 | S | 3.3659286 | 3.3659286 | agrees |
| 5.1 | density of -E at r^2 = 1/2 | −0.91208791 | −0.91208791 | agrees |
| 5.2 | density of S at r^2 = 1/2 | −0.56520147 | 0.42380952 | differs |
| App. | a_0 | −0.0144 | −0.0144 | agrees |
| App. | a_1 | 1.84432 | 1.84432 | agrees |
| App. | a_2 | −19.861472 | −19.861472 | agrees |
| App. | a_3 | 90.821683 | 90.821683 | agrees |
| App. | a_4 | −220.47958 | −226.63817 | differs |
| App. | a_5 | 337.10582 | 337.10582 | agrees |
| App. | a_6 | −312.56523 | −308.31565 | differs |
| App. | a_7 | −35262.157 | 173.3632 | differs |
| App. | a_8 | −58.1376 | −58.1376 | agrees |
| App. | a_9 | 10.6496 | 10.6496 | agrees |
| App. | a_10 | −0.8192 | −0.8192 | agrees |
| 4.20 | xi at γ = (γ_max + γ_min)/2 | 0.95596025 | 0.95596025 | agrees |
| 4.24 | φ₁- at the same γ | 1.1204295 | 1.1204295 | agrees |
| 4.25 | φ₂- at the same γ | 0.0020730319 | 0.0020730319 | agrees |
| 5.9 | J₁- by Lauricella functions | −0.26462731 | 4.6690312 | differs |
| 5.10 | J₂- by Lauricella functions | 1.9373068 | 1.6998962 | differs |

## 5. The B-field

On the sphere with radius 1/sin ϕ the paper has, from (2.7),

b = q sin²θ/(sin²ϕ (cos²(θ/2) + sin²(θ/2)/sin ϕ)²).

The flux is H = db. Without other fields on the sphere, the field equation d∗H = 0 requires H to be a constant times the volume form. For the printed b the ratio depends on θ: at γ = 4/5 it is 0.098, and the correct constant is 2q sin ϕ = 0.24. The paper [11], from which the field is taken, prints the same expression, and gives H below it. The B-field that belongs to that H has cos²ϕ and sin²ϕ in the denominators of (2.7), like the metric there. Then

b = q sin²θ/sin²ϕ,

and similarly for the other sphere with cos²ϕ. For sin ϕ = 1 both forms agree.

With this field, and χ = cos²θ, the first integral times χ(1 − χ) is a polynomial of third degree in χ, with the leading coefficient −(1 − q²)α²(Λ₁² − Λ₂²)/sin²ϕ. The solutions on the two spheres have therefore the same form as on AdS₃ × S³ × T⁴, with elliptic integrals [12]. The formulas of the paper with Lauricella functions solve the string equations for the printed field, which is not a string background.

## 6. Corrections with the B-field as printed

**Formulas that differ from the reference, and what replaces them.**

| eq. | printed | correct |
|---|---|---|
| (4.7), U₄ | C_w² + (Λ_w)² | (C_w² + α²(Λ_w)²)/(2(α² − β²)) |
| (5.2) | − αΛ_φ r² | + αΛ_φ r²; the final form (5.8) is right |
| appendix, a₄ | (12Λ₁)² | 12Λ₁² |
| appendix, a₆ | 4(13C_θ(α² − β²) + … + 4qα(…) − sin ϕ(…)) | 4(13C_θ(α² − β²) + … + 4qα(…)) − sin ϕ(…) |
| appendix, a₇ | 97α²(97Λ₁² − 104Λ₂²) | α²(97Λ₁² − 104Λ₂²) |
| (5.9), second term | b₁₂ = b₁₃ = 1 | b₁₂ = b₁₃ = −1 |
| (5.9), third term | b₂ = −1, b₁₂ = b₁₃ = 1 | b₂ = 1, b₁₂ = b₁₃ = −1 |
| (5.10), third term | (1 − γmax(1 − sin ϕ)) in front | its power −2 |

The constant U₄ also belongs in the Virasoro constraint (4.9): the sum of the three constants is −2U₄, and not zero, if the string moves along S¹.

## 7. What Lean 4 certifies

**The theorems of string_reductions.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| flux_constant | For b = q sin²θ/S², S = sin ϕ, the derivative is 2qS times the volume form’s coefficient |
| flux_printed | The derivative of the printed b as a function of γ. It vanishes at γ = 1/(1 + S), not at the equator γ = 1/2 |
| sphere_cubic | With the correct field the first integral gives a cubic in χ with the leading coefficient above |
| polynomial_1611 | The polynomial of the appendix, with all eleven coefficients, a₄, a₆ and a₇ corrected, for all parameters |
| cubic_ads | The cubic for AdS₃; with q replaced by −q it is the one of this paper |

**What is assumed.** The integral forms are checked numerically. The field equation is used as a known fact and not derived in Lean.

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The formulas with Lauricella functions were copied by hand.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/nr_strings.erl examples/lean/certificates/string_reductions.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1611.00041 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1611.00041_AdS3_S3_S3_S1/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1611.00041: 36 comparisons; printed form agrees in 27,
         differs in 9; of 9 corrected forms 9 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1611.00041
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| radii, flux | sin ϕ = 3/5, q = 1/5: run/2 in nr_strings.erl |
| constants on the spheres | z/0 and ct/0 |
| constants on AdS₃ | ads/2 and adsd/1 |
| point for the local comparisons | γ = 4/5: run/2 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
App. a_7 -35262.15680 173.3632000 DIFFERS
       corrected 173.3632000 agrees (1.0e-99)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  string_reductions.lean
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

The results for AdS₃ are confirmed. Those for the spheres are, with the corrections, right for the B-field as printed. That field comes from a misprint in the literature. For the correct background the solutions are elliptic.

## References

[1] P. Bozhilov. String solutions in AdS₃ × S³ × S³ × S¹ with B-field. Int. J. Mod. Phys. A32, 1750007 (2017). <https://arxiv.org/abs/1611.00041>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] A. Babichenko, B. Stefanski, K. Zarembo. Integrability and the AdS(3)/CFT(2) correspondence. JHEP 1003, 058 (2010). <https://arxiv.org/abs/0912.1723>

[8] A. Cagnazzo, K. Zarembo. B-field in AdS(3)/CFT(2) Correspondence and Integrability. JHEP 1211, 133 (2012). <https://arxiv.org/abs/1209.4049>

[9] A. Sfondrini. Towards integrability for AdS₃/CFT₂. J. Phys. A48, 023001 (2015). <https://arxiv.org/abs/1406.2971>

[10] J. P. Gauntlett, R. C. Myers, P. K. Townsend. Supersymmetry of Rotating Branes. Phys. Rev. D 59, 025001 (1998). <https://arxiv.org/abs/hep-th/9809065>

[11] R. Borsato, O. O. Sax, A. Sfondrini, B. Stefański. The AdS₃ × S³ × S³ × S¹ worldsheet S matrix (2015). <https://arxiv.org/abs/1506.00218>

[12] C. Ahn, P. Bozhilov. String solutions in AdS₃ × S³ × T⁴ with NS-NS B-field (2014). <https://arxiv.org/abs/1404.7644>

[13] A. Banerjee, K. L. Panigrahi, M. Samal. A note on oscillating strings in AdS₃ × S³ with mixed three-form fluxes (2015). <https://arxiv.org/abs/1508.03430>

[14] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[15] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

