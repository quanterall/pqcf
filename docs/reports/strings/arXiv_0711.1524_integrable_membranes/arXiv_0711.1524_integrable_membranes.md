# Integrable systems from membranes on AdS₄ × S⁷, recalculated and checked with Lean 4: the formulas of arXiv:0711.1524

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the reductions of membranes on AdS₄ × S⁷ to the Neumann-Rosochatius system and to the continuous SU(2) spin chain, as summarised by Bozhilov [1]. The reference values are computed in PQCF from the membrane action, its constraints and its momenta. All 15 formulas compared agree with the paper. Among them is the general Lagrangian, in which an earlier paper lacked the terms with time derivatives. The energy-charge relation and the central steps of the spin chain limit are also proved in Lean 4.

**Keywords:** AdS/CFT, membranes, M-theory, strings, PQCF, Rust, Lean 4, reproduction, spin chains, integrable systems

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Rotating strings on AdS₅ × S⁵ reduce to the Neumann-Rosochatius system [7], which also contains spiky strings and giant magnons [8]. The spectrum of operators with large charges in N = 4 super Yang-Mills theory is that of an integrable spin chain at one loop [9]. In the continuous limit, the action of the SU(2) chain is that of fast rotating strings on R × S³ [10] [11]. The same holds for the SU(3) chain and strings on R × S⁵ [12].

The paper [1] summarises two results for membranes: the reduction to the Neumann-Rosochatius system [13] and the SU(2) spin chain [14].

## 2. What is compared

- **Compared**: in Section 2.1, both forms of the Lagrangian, A², the phases, the Lagrangian of the Neumann-Rosochatius system and the two constraints; in Section 2.2, E, J and the energy-charge relations of membranes and strings; in Section 3, the limit of fast rotation, the action on the small circle, the spin chain action and λ̃.
- **Not checked**: the equivalence of the action with those of Nambu-Goto and Polyakov, which the paper quotes, and the quantum spin chain.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The membranes are given by their radii, phases and all derivatives of these, as independent numbers. The metric, its determinant and the gauge-fixed action follow by definition. The momenta are derivatives of the action by the velocities.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [15]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The limit.** The rotation is fast: κ → ∞, while κ times every time derivative stays finite. It is taken at κ = 2⁶⁰ with the time derivatives set to y/κ. What is dropped is of relative order 1/κ², about 1e-36. The limit of a small circle is taken in the same way at a = 2⁻⁶⁰ with ab fixed.

**Lean 4** [16] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [17] and were checked with lean-check [18].

## 4. Results

All 15 comparisons agree with the paper as printed.

**S.: section without equation numbers. H is compared as the difference of the constraint: the right side is the printed constant plus the constraint, which need not vanish.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.2.1 | membrane: Lagrangian, general rₐ, μₐ | −21.649919 | −21.649919 | agrees |
| S.2.1 | membrane: Lagrangian, r₁(ξ), r₃(η) | −8.4148705 | −8.4148705 | agrees |
| S.2.1 | membrane: A² | 1.327104 | 1.327104 | agrees |
| S.2.1 | membrane: dμₐ/dξ, from the conserved momentum | 0.11111111 | 0.11111111 | agrees |
| S.2.1 | membrane: Neumann-Rosochatius Lagrangian | −8.8102176 | −8.8102176 | agrees |
| S.2.1 | membrane: Hamiltonian, from the constraints | 2.6031847 | 2.6031847 | agrees |
| 2.10 | membrane: sum of ωₐCₐ, from G₀₁ | −0.81732426 | −0.81732426 | agrees |
| S.2.2 | membrane: E, density over ξ | 35.997416 | 35.997416 | agrees |
| S.2.2 | membrane: J₁, density over ξ | 6.7510898 | 6.7510898 | agrees |
| S.2.2 | membrane: sum of Jₐ/ωₐ over E/κ | 1.9480093 | 1.9480093 | agrees |
| S.2.2 | string: sum of Jₐ/ωₐ over E/κ | 0.65136111 | 0.65136111 | agrees |
| S.3 | membrane, limit: Lagrangian | −11.00826 | −11.00826 | agrees |
| S.3 | membrane, r₃ and r₄ fixed: Lagrangian | 0.7748573 | 0.7748573 | agrees |
| S.3 | membrane: SU(2) spin chain | 0.4711227 | 0.4711227 | agrees |
| S.3 | λ̃ | 67883.313 | 67883.313 | agrees |

The first line is the Lagrangian for general radii and phases. In [13] it is printed without the time derivatives of the radii and phases, which our report on that paper corrects. The form here has these terms, and the same value as our corrected form.

## 5. The size of the small circle

The effective coupling λ carries a tilde in the paper, which the PDF of this report omits.

The two coordinates r₃ and r₄ lie on a circle of radius a and depend on σ₂, so that the membrane does not shrink to a string. On r₁² + r₂² = 1 − a² the coefficient of (∂₁φ)² is exactly

(1 − a²)(sin² 2ψ + a² cos² 2ψ).

It is the one of the spin chain, sin² 2ψ, only for a → 0, as the paper says. But the whole potential has the factor (ab)². For a fixed b, λ̃ would vanish in the limit. A finite λ̃ then needs a large b, that is, many windings on a small circle. The paper does not say this. The factor (1 − a²)² of λ̃ in the earlier paper is dropped here, which is consistent in the limit. In this paper the radius is called ε.

## 6. What Lean 4 certifies

**The theorems of spin_chains.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| metric_tt | The limit of G₀₀, with all terms that are dropped |
| membrane_determinant | det G for r₃, r₄ on the small circle |
| circle_coefficients | The coefficient of φ′² on the circle, for every ε |
| lambda_tilde | λ̃ from the coefficients of the action |
| energy_charge | The relation between E/κ and J₁/ω₁ + J₂/ω₂ |

**What is assumed.** The step from the action to the reduced Lagrangian is checked numerically and not in Lean.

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
ls comparison/bozhilov/chains.erl examples/lean/certificates/spin_chains.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0711.1524 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0711.1524_integrable_membranes/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0711.1524: 15 comparisons; printed form agrees in 15,
         differs in 0; of 0 corrected forms 0 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0711.1524
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| membrane | l = 2/3, R = 5/4, λ⁰ = 2/3, T₂ = 3/10, κ = 11/5, ε = 3/5, b = 7/5, α = 4/5, β = 3/10, γ = 9/7: mp/0 in membranes.erl; δ = 2/9 |
| ω, μ′ | ω₁, ω₂ = 3/4, −6/5; μ₁′, μ₂′ = 1/9, 5/4: w12/0, p12/0 in chains.erl |
| limits | κ = 2⁶⁰: big/0; ε = 2⁻⁶⁰: su2/4 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.3 lambda-tilde 67883.31322 67883.31322 agrees (7.5e-37)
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

The program is in the folder comparison/bozhilov [19]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

Every formula we compared is right.

## References

[1] P. Bozhilov. Integrable systems from membranes on AdS₄ × S⁷. Fortsch. Phys. 56, 373 (2008). <https://arxiv.org/abs/0711.1524>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[8] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[9] J. A. Minahan, K. Zarembo. The Bethe-Ansatz for N=4 Super Yang-Mills. JHEP 0303 (2003) 013. <https://arxiv.org/abs/hep-th/0212208>

[10] M. Kruczenski. Spin chains and string theory. Phys. Rev. Lett. 93, 161602 (2004). <https://arxiv.org/abs/hep-th/0311203>

[11] M. Kruczenski, A. V. Ryzhov, A. A. Tseytlin. Large spin limit of AdS₅ × S⁵ string theory and low energy expansion of ferromagnetic spin chains. Nucl. Phys. B692, 3 (2004). <https://arxiv.org/abs/hep-th/0403120>

[12] R. Hernandez, E. Lopez. The SU(3) spin chain sigma model and string theory. JHEP 0404 (2004) 052. <https://arxiv.org/abs/hep-th/0403139>

[13] P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). <https://arxiv.org/abs/0704.3082>

[14] P. Bozhilov. Spin chain from membrane and the Neumann-Rosochatius integrable system. Phys. Rev. D76, 106003 (2007). <https://arxiv.org/abs/0706.1443>

[15] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[16] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[17] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[18] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[19] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

