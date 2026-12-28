# Spin chain from membrane, recalculated and checked with Lean 4: the formulas of arXiv:0706.1443

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the limit in which a rotating membrane on AdS₄ × S⁷ has the action of the continuous SU(2) spin chain, published by Bozhilov [1]. The reference values are computed in PQCF from the membrane and string actions, with all derivatives as independent numbers. Of 47 formulas compared, 46 agree with the paper: the induced metrics, the fast-rotation limits, the spin chain actions, the coupling and the comparison with the Neumann-Rosochatius system. In (2.8), a derivative by τ must be one by t. The central steps are also proved in Lean 4.

**Keywords:** AdS/CFT, membranes, M-theory, strings, PQCF, Rust, Lean 4, reproduction, spin chains, integrable systems

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. The spectrum of operators with large charges in N = 4 super Yang-Mills theory is that of an integrable spin chain at one loop [7]. In the continuous limit, the action of the SU(2) chain is that of fast rotating strings on R × S³ [8] [9]. The same holds for the SU(3) chain and strings on R × S⁵ [10].

The paper [1] asks if membranes on AdS₄ × S⁷ give such an action without shrinking to strings. It finds an ansatz with this property and compares it with the reduction to the Neumann-Rosochatius system in [11] and [12]. A different membrane with a spin chain limit is in [13].

## 2. What is compared

- **Compared**: for strings, the induced metric, its limit, both forms of the action (2.8), the coefficients, and the actions (2.9) to (2.11); for membranes, (3.10), the metric in the new coordinates, its limit, (3.12), (3.14), (3.15) and λ̃; in Section 4, the metrics, the Lagrangians, the constraints, the limits (4.3), (4.5) and (4.6), and the statement that they coincide with those of the spin chains.
- **Not checked**: the quantum spin chain itself. Its continuous limit is taken from the literature.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The strings and membranes are given by their radii, phases and all derivatives of these, as independent numbers. The metric, its determinant and the gauge-fixed action follow by definition. ∂₁α and ∂₂α are fixed by the constraints G₀₁ = G₀₂ = 0. The momentum of α is the difference quotient of the action.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [14]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The limit.** The rotation is fast: κ → ∞, while κ times every time derivative stays finite. It is taken at κ = 2⁶⁰ with the time derivatives set to y/κ. What is dropped is of relative order 1/κ², about 1e-36. The limit of a small circle is taken in the same way at a = 2⁻⁶⁰ with ab fixed.

**Lean 4** [15] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [16] and were checked with lean-check [17].

## 4. Results

46 of the 47 comparisons agree with the paper as printed.

**S.: section without equation numbers. Some quantities are multiplied or divided by κ, which is 2⁶⁰ in the limits.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.2 | string: G₀₀ | −5.52101 | −5.52101 | agrees |
| S.2 | string: G₀₁ | −1.3184789 | −1.3184789 | agrees |
| S.2 | string: G₁₁ | 2.2739046 | 2.2739046 | agrees |
| S.2 | string, limit: G₀₀ | 4.5112402 | 4.5112402 | agrees |
| S.2 | string, limit: G₁₁ | 2.3295168 | 2.3295168 | agrees |
| S.2 | string, limit: G₀₁/κ | −1.1905313 | −1.1905313 | agrees |
| S.2 | string, limit: action, first form, times κ | 1.5175432 | 1.5175432 | agrees |
| 2.8 | string, limit: action, second form, times κ | 1.9504147e18 | 1.5175432 | differs |
| S.2 | string: P(α)/κ | 7.3631078 | 7.3631078 | agrees |
| S.2 | string: first coefficient over κ | 1.171875 | 1.171875 | agrees |
| S.2 | string: second coefficient times κ | 0.19132653 | 0.19132653 | agrees |
| 2.9 | string: SU(3) spin chain, times κ | 1.5175432 | 1.5175432 | agrees |
| 2.10 | string: SU(2), r₃ = ε | 1.5016256 | 1.5016256 | agrees |
| 2.11 | string: SU(2) spin chain, times κ | 1.5016256 | 1.5016256 | agrees |
| S.4.1 | string: G₀₀ | −7.0254059 | −7.0254059 | agrees |
| S.4.1 | string: G₁₁ | 1.2032982 | 1.2032982 | agrees |
| S.4.1 | string: G₀₁ | −0.0012929304 | −0.0012929304 | agrees |
| 4.2 | string: Lagrangian | −2.7818699 | −2.7818699 | agrees |
| S.4.1 | string: A² | 0.20897959 | 0.20897959 | agrees |
| S.4.1 | string: Lagrangian by Cᵢ | −2.7818699 | −2.7818699 | agrees |
| S.4.1 | string: Neumann-Rosochatius Lagrangian | −0.78001625 | −0.78001625 | agrees |
| S.4.1 | string, equal frequencies: Lagrangian | −0.69324985 | −0.69324985 | agrees |
| S.4.1 | string, equal frequencies: G₀₁ | −1.2290008 | −1.2290008 | agrees |
| 4.3 | string, equal frequencies, limit: Lagrangian | −0.11146998 | −0.11146998 | agrees |
| S.4.1 | string: L(SC) on functions of ξ, and L(lim) | −0.11146998 | −0.11146998 | agrees |
| 3.10 | membrane: G₀₀ | 4.5863512 | 4.5863512 | agrees |
| 3.10 | membrane: G₀₂ | 2.2474293 | 2.2474293 | agrees |
| 3.10 | membrane: G₁₂ | −2.4333646 | −2.4333646 | agrees |
| S.3 | membrane, new coordinates: G₀₀ | 53.585116 | 53.585116 | agrees |
| S.3 | membrane, new coordinates: G₀₁ | −26.047548 | −26.047548 | agrees |
| S.3 | membrane, new coordinates: G₁₂ | −7.2099628 | −7.2099628 | agrees |
| S.3 | membrane, limit: G₀₀ | 10.951471 | 10.951471 | agrees |
| S.3 | membrane, limit: G₀₁/κ | −3.5297784 | −3.5297784 | agrees |
| S.3 | membrane, limit: −∂₁α from G₀₁ = 0 | −0.74647123 | −0.74647123 | agrees |
| 3.12 | membrane, limit: Lagrangian | −11.00826 | −11.00826 | agrees |
| 3.14 | membrane, r₃ and r₄ fixed: Lagrangian, first form | 0.7748573 | 0.7748573 | agrees |
| 3.14 | membrane, r₃ and r₄ fixed: Lagrangian | 0.7748573 | 0.7748573 | agrees |
| 3.15 | membrane: SU(2) spin chain | 0.4711227 | 0.4711227 | agrees |
| S.3 | λ̃ | 27805.005 | 27805.005 | agrees |
| 4.4 | membrane: Lagrangian | −8.5600557 | −8.5600557 | agrees |
| S.4.2 | membrane: Ã² | 1.327104 | 1.327104 | agrees |
| S.4.2 | membrane: Neumann-Rosochatius Lagrangian | −8.8102176 | −8.8102176 | agrees |
| S.4.2 | membrane, equal frequencies: Lagrangian | −6.7733805 | −6.7733805 | agrees |
| S.4.2 | membrane, equal frequencies: G₀₁ | −0.10941586 | −0.10941586 | agrees |
| 4.5 | membrane, equal frequencies, limit: Lagrangian | −4.7067806 | −4.7067806 | agrees |
| 4.6 | membrane, equal frequencies, limit: by ψ | −7.3543447 | −7.3543447 | agrees |
| S.4.2 | membrane: (3.15) on functions of ξ, and (4.6) | −4.4489246 | −4.4489246 | agrees |

## 5. The one correction

(2.8) is an integral over t = κτ, but its first bracket has ∂₀ = ∂/∂τ. It must be ∂/∂t, as in the first form of the same action and in (2.9). The printed value is too large by the factor κ. Nothing that follows is affected.

## 6. The size of the small circle

The effective coupling λ carries a tilde in the paper, which the PDF of this report omits.

The two coordinates r₃ and r₄ lie on a circle of radius a and depend on σ₂, so that the membrane does not shrink to a string. On r₁² + r₂² = 1 − a² the coefficient of (∂₁φ)² is exactly

(1 − a²)(sin² 2ψ + a² cos² 2ψ).

It is the one of the spin chain, sin² 2ψ, only for a → 0, as the paper says. But the whole potential has the factor (ab)². For a fixed b, λ̃ would vanish in the limit. A finite λ̃ then needs a large b, that is, many windings on a small circle. The paper does not say this. The Neumann-Rosochatius limit (4.5) has the coefficient (1 − a²) sin² 2ψ for every a, because there the phases of r₃ and r₄ do not contain α.

## 7. What Lean 4 certifies

**The theorems of spin_chains.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| metric_tt | The limit of G₀₀, with all terms that are dropped |
| string_potential | The two forms of the action before and in (2.8) are equal |
| membrane_determinant | det G for r₃, r₄ on the small circle, (3.14) |
| circle_coefficients | The coefficients of φ′² in (3.14) and (4.5) on the circle, for every a |
| lambda_tilde | λ̃ from the coefficients of the action |

**What is assumed.** That higher powers of 1/κ can be dropped is checked numerically and not in Lean.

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
ls comparison/bozhilov/chains.erl examples/lean/certificates/spin_chains.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0706.1443 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0706.1443_spin_chain_membrane/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0706.1443: 47 comparisons; printed form agrees in 46,
         differs in 1; of 1 corrected forms 1 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0706.1443
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| string | R = 5/4, T = 3/7, λ⁰ = 2/3, κ = 11/5, α = 4/5, β = 3/10: st/0 in chains.erl |
| membrane | l = 2/3, R = 5/4, T₂ = 3/10, a = 3/5, b = 7/5, γ = 9/7: mp/0 in membranes.erl |
| limits | κ = 2⁶⁰: big/0; a = 2⁻⁶⁰: su2/4 |
| radii, derivatives | at the start of each function of chains.erl |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.8) string, limit: action, second form, times kappa
       1.95041467e+18 1.517543223 DIFFERS
       corrected 1.517543223 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  spin_chains.lean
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

The program is in the folder comparison/bozhilov [18]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 10. Conclusion

The membrane has the action of the SU(2) spin chain in the limit described, and the comparison with the Neumann-Rosochatius system is right.

## References

[1] P. Bozhilov. Spin chain from membrane and the Neumann-Rosochatius integrable system. Phys. Rev. D76, 106003 (2007). <https://arxiv.org/abs/0706.1443>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] J. A. Minahan, K. Zarembo. The Bethe-Ansatz for N=4 Super Yang-Mills. JHEP 0303 (2003) 013. <https://arxiv.org/abs/hep-th/0212208>

[8] M. Kruczenski. Spin chains and string theory. Phys. Rev. Lett. 93, 161602 (2004). <https://arxiv.org/abs/hep-th/0311203>

[9] M. Kruczenski, A. V. Ryzhov, A. A. Tseytlin. Large spin limit of AdS₅ × S⁵ string theory and low energy expansion of ferromagnetic spin chains. Nucl. Phys. B692, 3 (2004). <https://arxiv.org/abs/hep-th/0403120>

[10] R. Hernandez, E. Lopez. The SU(3) spin chain sigma model and string theory. JHEP 0404 (2004) 052. <https://arxiv.org/abs/hep-th/0403139>

[11] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[12] P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). <https://arxiv.org/abs/0704.3082>

[13] W.-Y. Wen. 2D Heisenberg model from rotating membrane. Nucl. Phys. B791, 164 (2008). <https://arxiv.org/abs/0705.2634>

[14] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[15] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[16] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[17] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[18] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

