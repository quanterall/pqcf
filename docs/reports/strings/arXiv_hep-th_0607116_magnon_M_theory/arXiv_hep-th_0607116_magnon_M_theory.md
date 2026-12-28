# Magnon-like dispersion relation from M-theory, recalculated and checked with Lean 4: the formulas of arXiv:hep-th/0607116

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the rotating membranes of Bozhilov and Rashkov [1]. The reference values are computed in PQCF at more than 390 bits, from the membrane action and from integrals over the worldvolume. The main result, a membrane on AdS₄ × S⁷ with the dispersion relation of a giant magnon with two angular momenta, agrees with the paper, and so do the three relations for strings. In the appendix on AdS₇ × S⁴ the energy and spins are half of what they should be, and the energy-charge relation (A.11) has the wrong sign and coefficient. The corrected relation is of the known form E − S ~ S^(1/3), which the paper says it is not. The solutions of the second part of the appendix do not satisfy their own condition r₁² − r₂² = 1.

**Keywords:** AdS/CFT, membranes, M-theory, strings, PQCF, Rust, Lean 4, reproduction, giant magnons

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Giant magnons are strings with the dispersion relation of the excitations of a spin chain [7]. For two angular momenta it was found in [8] [9]. Rotating membranes have been studied in [10] [11] [12] [13].

The paper [1] finds a membrane on AdS₄ × S⁷ with the dispersion relation of a giant magnon with two angular momenta. Its appendix has membranes on AdS₇ × S⁴ with two spins. The first result was generalised in [14].

## 2. What is compared

- **Compared**: K, V, M², the charges and the energy-charge relation in Section 2; the four relations for strings in Section 3; in Appendix A.1, K², V, the turning points, the orbit, the solutions, the normalization, the charges in both forms, their limits and (A.11); in Appendix A.2, the solutions (A.24) and (A.25), the turning points, the integrals, their limits, (A.28) and (A.31).
- **Not checked**: the general equations of motion for θ ≠ 0 in Appendix A.1, which the paper does not solve.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The action and the constraints of the membrane, gauge fixed as in the paper, are evaluated from the metric of the background and the ansatz: G₀₀, G₀₁, G₀₂ and the determinant of the 2 × 2 block, with the derivatives of all coordinates given as numbers. The solutions, charges and normalization conditions are integrals, computed by tanh-sinh quadrature [15] to a relative accuracy of about 1e-45. The spatial coordinates run from 0 to 2π.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The limits.** For large charges the integrals of Appendix A.1 are known in closed form at A = 0. They are evaluated at a²/(b² − a²) = 2¹⁰⁰.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

39 of the 56 comparisons agree with the paper as printed. One of the 17 differences has no corrected form: the solutions of Appendix A.2 are not solutions.

**S.: section without equation numbers. Ratios are given where the quantity itself tends to infinity.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.6 | K, from det G(ij) | −2.1490186 | −2.1490186 | agrees |
| 2.6 | V, from G₀₀ | 3.8828644 | 3.8828644 | agrees |
| 2.7 | M²: zero of G₀₀ | 0.64 | 0.64 | agrees |
| 2.9 | E | 23.71907 | 23.71907 | agrees |
| 2.10 | J₁ | 51.621775 | 51.621775 | agrees |
| 2.11 | J₂/cos²θ₀ | 43.254505 | 43.254505 | agrees |
| 2.12 | E − J₂/(2 cos(θ₀)) at M = 1 | 26.420742 | 26.420742 | agrees |
| S.3 | string, φ₃ = 0 | 11.244266 | 11.244266 | agrees |
| S.3 | string, φ₂ = 0 | 12.052398 | 12.052398 | agrees |
| S.3 | string, ψ fixed | 8.2809043 | 8.2809043 | agrees |
| S.3 | string, all Δφs π/2: with λ | 10.571454 | 10.571454 | agrees |
| A.4 | K²(ρ), from det G(ij) | 0.22746648 | 0.22746648 | agrees |
| A.4 | V(ρ, α), from G₀₀ | 1.0335541 | 1.0335541 | agrees |
| A.5 | ρ′², θ = 0 | 1.0517154 | 1.0517154 | agrees |
| A.7 | a² | 1.7777778 | 1.7777778 | agrees |
| A.7 | b² | 2.5955556 | 2.5955556 | agrees |
| A.7 | c² | 0.28839506 | 0.28839506 | agrees |
| S.A.1 | x₊ | 5.1857482 | 5.1857482 | agrees |
| S.A.1 | x₋ | 1.1620779 | 1.1620779 | agrees |
| S.A.1 | orbit: argument of sn over α | 1.8261809 | 1.8261809 | agrees |
| S.A.1 | ξ²(x) | 0.044098478 | 0.044098478 | agrees |
| S.A.1 | ξ²(α), with −ν | 0.035587804 | 0.044098478 | differs |
| A.8 | normalization, first form | 0.38560539 | 0.38560539 | agrees |
| A.8 | normalization, second form | 0.38560539 | 0.38560539 | agrees |
| A.9 | E, first form | 23.018713 | 46.037426 | differs |
| A.9 | E, second form | 23.018713 | 46.037426 | differs |
| A.10 | S, first form | 6.4349929 | 12.869986 | differs |
| A.10 | S, second form | 6.4349929 | 12.869986 | differs |
| S.A.1 | large charges: c²/(b² - a²) | 1 | 1 | agrees |
| S.A.1 | large charges: E | 0.5 | 1 | differs |
| S.A.1 | large charges: S | 0.5 | 1 | differs |
| A.11 | energy-charge relation: ratio of the terms | −0.0092592593 | 1 | differs |
| S.A.1 | no winding: E/√(2(S₁² + S₂²)) | 1 | 1 | agrees |
| A.17 | solutions: (r₁r₁′)²/(r₂r₂′)², r₂² = 9/10 | 0.11597137 | 1 | differs |
| A.24 | (r₂²r₂′)², r₂² = 1/2 | 0.42527488 | 0.42527488 | agrees |
| A.25 | relation of the constants: C(r₂), by the constraint | 2.4482313 | 2.269898 | differs |
| S.A.2 | first case: y₁ | −0.54217633 | −0.54217633 | agrees |
| S.A.2 | first case: y(max) | 1.4868929 | 1.4868929 | agrees |
| S.A.2 | second case: y(min) | 0.069046385 | 0.069046385 | agrees |
| S.A.2 | second case: y(max) | 0.8756702 | 0.8756702 | agrees |
| S.A.2 | A | −0.82696759 | −0.82696759 | agrees |
| S.A.2 | B² | 0.390625 | 0.390625 | agrees |
| S.A.2 | first case: ξ²(y) | 0.088056901 | 0.088056901 | agrees |
| A.26 | first case: normalization | 0.46080663 | 0.46080663 | agrees |
| A.27 | first case: I | 3.0713908 | 3.0713908 | agrees |
| S.A.2 | E/Λ, over I + 2π | 4.1887902 | 8.3775804 | differs |
| S.A.2 | S/Λ, over I | 2.0943951 | 4.1887902 | differs |
| S.A.2 | second case: ξ²(y) | 0.41233615 | 0.41233615 | agrees |
| A.29 | second case: normalization | 0.50349599 | 0.50349599 | agrees |
| A.30 | second case: J | 1.8122205 | 1.8122205 | agrees |
| S.A.2 | first case, large charges: normalization | 1 | 1 | agrees |
| S.A.2 | first case, large charges: I | 18.907272 | 6.302424 | differs |
| A.28 | term with C(r₂) | 1354.8422 | 903.22813 | differs |
| A.28 | term with Λ | 7526.9011 | 836.32234 | differs |
| A.31 | coefficient of E², less 1 | 1.3131225 | 0.21220659 | differs |
| A.31 | term with Λ | 16407.709 | 32815.418 | differs |

## 5. The energy-charge relation (A.11)

For large charges, E² and 2(S₁² + S₂²) have the same leading term. Their difference is one order lower. The paper calculates it from the leading terms of E and S. But the mean of sinh²ρ, which gives S, is the mean of cosh²ρ, which gives E, minus 1, and this 1 contributes to the same order. With m the mean of cosh²ρ and b² − a² = a²/(2m − 1),

2(S₁² + S₂²) − E² ∝ (m − 1)²b² − m²a² = −a² m (3m − 2)/(2m − 1).

For large m this is −3 times the value in the paper. Together with the factor 2 in E and S the result is

(E² − 2(S₁² + S₂²))³ = 864 (l R)⁶ (π²T₂Λ₁²)² (1 + S₁²/S₂²) E⁴,

where l is the Planck length l_p and Λ₁² the winding number. The printed relation has 2(S₁² + S₂²) − E² on the left and 8 instead of 864. It would need E² &lt; 2(S₁² + S₂²). From the corrected relation, E − √(2(S₁² + S₂²)) grows like the power 1/3 of the charges. This is the generalisation of E − S ~ S^(1/3) to two spins, which the paper says (A.11) does not give.

## 6. The second solution, Appendix A.2

The same membrane is described there by r₁ = cosh ρ and r₂ = sinh ρ with a Lagrange multiplier Λ, which the paper takes to be constant. (A.24) and (A.25) then follow correctly. But r₁² − r₂² = 1 demands r₁r₁′ = r₂r₂′ at every point. This holds only if a² = b² and 4λ⁰Λ = −3a², which we prove in Lean. The multiplier must therefore depend on ξ². The right solution for this ansatz is that of Appendix A.1.

The relations (A.28) and (A.31), which the paper presents as generalisations of the known laws, thus do not belong to a membrane. For completeness we checked how they follow from (A.24). The table has corrected values for them too, marked as differing where the printed coefficient does not follow.

## 7. Corrections

**Formulas that differ from the reference, and what replaces them. l R stands for l_p R.**

| place | printed | correct |
|---|---|---|
| ξ²(α), after (A.7) | Π(φ₂, −ν, k) | Π(φ₂, ν, k), as for ξ²(x) |
| (A.9), and its limit | π²c/(2λ⁰); (2π l R)²a²/(2λ⁰(b² − a²)) | twice this |
| (A.10), and its limit | π²c/(4λ⁰); (2π l R)²a²/(4λ⁰(b² − a²)) | twice this |
| (A.11) | see above | see above |
| constants, after (A.25) | 8c²C(α)² + C(r₁) + C(r₂) | 8c²C(α)² + (a² + 4λ⁰Λ)C(r₁) + C(r₂) |
| E and S before (A.27) | π/(2λ⁰), π/(4λ⁰) | π/λ⁰, π/(2λ⁰) |
| I for large charges, after (A.27) | the 4th root as printed | divided by 3 |
| (A.28), second term | Γ(1/4)⁸(l R)²/(2⁴λ⁰) | Γ(1/4)⁸(l R)²/(36(λ⁰)²) |
| (A.28), term with Λ | as printed | divided by 9 |
| (A.31), coefficient of E² | 1 + (2/π²)(2 l R)²(2λ⁰T₂Λ₁²)²(1 + S₁²/S₂²) | 1 + 8√(π l R c/(3λ⁰E)) |
| (A.31), term with Λ | as printed | multiplied by 2 |

The factor 2 in the charges follows from the paper’s own first lines of (A.9) and (A.10): the integral over ξ¹ gives 2π, and the integral over ξ² is twice the way between the turning points. In Appendix A.2 the same can be seen at ρ = 0, where I = 0: the energy is (2 l R)²Λ₀⁰/(2λ⁰) times the area 4π², and the printed form gives half of it.

## 8. What Lean 4 certifies

**The theorems of membranes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| dispersion | The energy-charge relation at M = 1, for f = 1, f = sin² and the string |
| next_order | The difference 2(S₁² + S₂²) − E² to the order needed for (A.11) |
| energy_charge | The corrected (A.11) follows from the limits of E and S |
| constant_multiplier | (A.24) and (A.25) satisfy r₁² − r₂² = 1 only if a² = b² |
| constants | The corrected relation of the integration constants |

**What is assumed.** The elliptic integrals, the limits of E and S and the step from the action to (A.24) are checked numerically or by hand and not in Lean.

## 9. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 10. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/membranes.erl examples/lean/certificates/membranes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0607116 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0607116_magnon_M_theory/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0607116: 56 comparisons; printed form agrees in 39,
         differs in 17; of 16 corrected forms 16 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0607116
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| Section 2 | l R = 2/3, θ₀ = 7/10, Λ₀² = 3/5, Λ₀³ = 8/5, M² = 16/25: rows/2 in membranes.erl |
| strings | T = 5/4, R = 7/5, ψ₀ = 9/10: rows/2 |
| Appendix A.1 | l R = 2/3, λ⁰ = 2/3, T₂ = 3/10, winding 2, Λ₀⁰ = 1: ads/0; A = 1/5: orbit/1 |
| Appendix A.2 | a, b, c = 3/2, 9/5, 6/5, Λ = 1/5: flat/1; / A / = 1/10, B = 3: limits/2 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(A.11) energy-charge relation: ratio of the terms
       -0.009259259259 1.000000000 DIFFERS
       corrected 1.000000000 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  membranes.lean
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

## 11. Conclusion

The main result, the magnon-like dispersion relation of a membrane, is confirmed. The appendix needs the corrections above. With them its first solution has the energy-charge relation expected of rotating membranes, and its second one is dropped.

## References

[1] P. Bozhilov, R. C. Rashkov. Magnon-Like Dispersion Relation from M-Theory. Nucl. Phys. B768, 193 (2007). <https://arxiv.org/abs/hep-th/0607116>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[8] N. Dorey. Magnon Bound States and the AdS/CFT Correspondence. J. Phys. A39, 13119 (2006). <https://arxiv.org/abs/hep-th/0604175>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] M. Axenides, E. G. Floratos, L. Perivolaropoulos. Rotating Toroidal Branes in Supermembrane and Matrix Theory. Phys. Rev. D66, 085006 (2002). <https://arxiv.org/abs/hep-th/0206116>

[11] S. A. Hartnoll, C. Nunez. Rotating membranes on G₂ manifolds, logarithmic anomalous dimensions and N=1 duality. JHEP 0302, 049 (2003). <https://arxiv.org/abs/hep-th/0210218>

[12] J. Hoppe, S. Theisen. Spinning membranes on AdS(p) × S(q) (2004). <https://arxiv.org/abs/hep-th/0405170>

[13] J. Brugues, J. Rojo, J. G. Russo. Non-perturbative states in type II superstring theory from classical spinning membranes. Nucl. Phys. B710, 117 (2005). <https://arxiv.org/abs/hep-th/0408174>

[14] P. Bozhilov. A note on two-spin magnon-like energy-charge relations from M-theory viewpoint (2006). <https://arxiv.org/abs/hep-th/0612175>

[15] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

