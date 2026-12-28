# Neumann and Neumann-Rosochatius systems from membranes on AdS₄ × S⁷, recalculated and checked with Lean 4: the formulas of arXiv:0704.3082

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the reduction of five types of membranes on AdS₄ × S⁷ to the Neumann and Neumann-Rosochatius integrable systems, published by Bozhilov [1]. The reference values are computed in PQCF from the membrane action, its constraints and the embedding. All reduced Lagrangians, Hamiltonians, constraints, charges and energy-charge relations agree with the paper. One intermediate formula, the general Lagrangian (3.26), lacks the terms with the time derivatives; the reduced Lagrangian after it contains them. That the constraints give the Hamiltonian is also proved in Lean 4.

**Keywords:** AdS/CFT, membranes, M-theory, strings, PQCF, Rust, Lean 4, reproduction, integrable systems

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Rotating strings on AdS₅ × S⁵ with several angular momenta [7] [8] have been compared with the gauge theory in [9]. They reduce to the Neumann system [10] and, with a more general ansatz, to the Neumann-Rosochatius system [11]. The latter also contains spiky strings [12] and giant magnons [13], as shown in [14].

The paper [1] finds membranes on AdS₄ × S⁷ that reduce to the same systems. The key is an ansatz in which two of the four radii in S⁷ are a sine and a cosine of one worldvolume coordinate. Without it the potential of the membrane has the fourth order in the coordinates. The results are used in [15] [16].

## 2. What is compared

- **Compared**: for each of the five embeddings (3.9), (3.12), (3.16), (3.21) and (3.25), the general Lagrangian, the reduced one, the Hamiltonian and the constraints; the energy (3.30), the angular momenta and all energy-charge relations in Section 3.3; from the review of strings, (2.21), the Hamiltonian after it and the energy-charge relation in conformal gauge.
- **Not checked**: the rest of the review of strings in Section 2, and the periodicity conditions.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The action and the constraints of the membrane, gauge fixed as in the paper, are evaluated from the metric of the background and the ansatz: G₀₀, G₀₁, G₀₂ and the determinant of the 2 × 2 block, with the derivatives of all coordinates given as numbers. The momenta are derivatives of this action with respect to the velocities.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [17]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**Lean 4** [18] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [19] and were checked with lean-check [20].

## 4. Results

34 of the 35 comparisons agree with the paper as printed.

**S.: section without equation numbers. The membranes are numbered (1) to (5) as their embeddings in the paper’s order. H is compared as the difference of the constraint: the left side is the printed H, the right side the printed constant plus the constraint, which need not vanish.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.10 | membrane (1): Lagrangian | −8.81968 | −8.81968 | agrees |
| 3.13 | membrane (2): Lagrangian | −6.4287998 | −6.4287998 | agrees |
| 3.17 | membrane (3): Lagrangian | −6.1375491 | −6.1375491 | agrees |
| 3.19 | membrane (3): in terms of Cₐ | −11.501811 | −11.501811 | agrees |
| 3.22 | membrane (4): Lagrangian | −20.32249 | −20.32249 | agrees |
| 3.26 | membrane (5): Lagrangian | −21.436862 | −21.649919 | differs |
| S.3.1 | membrane (1), Neumann: Lagrangian | −1.4540883 | −1.4540883 | agrees |
| S.3.1 | membrane (1): H, from the constraint | 0.23964292 | 0.23964292 | agrees |
| 3.15 | membrane (2), Neumann: Lagrangian | −2.3261183 | −2.3261183 | agrees |
| S.3.1 | membrane (2): H, from the constraint | 1.0538338 | 1.0538338 | agrees |
| 3.20 | membrane (3), Neumann-Rosochatius: Lagrangian | −2.6685726 | −2.6685726 | agrees |
| S.3.2 | membrane (3): H, from the constraint | 1.0355192 | 1.0355192 | agrees |
| S.3.2 | membrane (3): sum of ωₐ₁Cₐ, from G₀₁ | −0.75150723 | −0.75150723 | agrees |
| 3.23 | membrane (4), r₁(σ₁), r₃(σ₂): Lagrangian | −6.7528791 | −6.7528791 | agrees |
| 3.24 | membrane (4), Neumann-Rosochatius: Lagrangian | −6.4858981 | −6.4858981 | agrees |
| S.3.2 | membrane (4): H, from the constraint | 2.052181 | 2.052181 | agrees |
| 3.27 | membrane (5), r₁(ξ), r₃(η): Lagrangian | −8.4148705 | −8.4148705 | agrees |
| S.3.2 | A² | 1.327104 | 1.327104 | agrees |
| 3.28 | dμₐ/dξ, from the conserved momentum | 0.11111111 | 0.11111111 | agrees |
| 3.29 | membrane (5), Neumann-Rosochatius: Lagrangian | −8.8102176 | −8.8102176 | agrees |
| S.3.2 | membrane (5): H, from the constraints | 2.6031847 | 2.6031847 | agrees |
| S.3.2 | membrane (5): sum of ωₐCₐ, from G₀₁ | −0.81732426 | −0.81732426 | agrees |
| 3.30 | E | 180.94275 | 180.94275 | agrees |
| S.3.3 | membrane (2): Jₐ, density over σ | 6.25 | 6.25 | agrees |
| S.3.3 | membrane (2): Jₐ, density over σ₁ | 39.269908 | 39.269908 | agrees |
| S.3.3 | membrane (2): J₃ | 16.919322 | 16.919322 | agrees |
| S.3.3 | membrane (3): Jₐ | 4.8134296 | 4.8134296 | agrees |
| S.3.3 | membranes (2), (4): E/κ by Jₐ | 82.246703 | 82.246703 | agrees |
| S.3.3 | membrane (3): E/κ by Jₐ | 82.246703 | 82.246703 | agrees |
| S.3.3 | membrane (5): Jₐ, density over ξ | 6.7510898 | 6.7510898 | agrees |
| S.3.3 | membrane (5): E, density over ξ | 35.997416 | 35.997416 | agrees |
| S.3.3 | membrane (5): sum of Jₐ/ωₐ over E/κ | 1.9480093 | 1.9480093 | agrees |
| 2.21 | string: Lagrangian | −0.70959549 | −0.70959549 | agrees |
| S.2 | string: Hamiltonian, from the constraints | 1.4798285 | 1.4798285 | agrees |
| S.2 | string: sum of Jₐ/ωₐ over E/κ | 0.93117234 | 0.93117234 | agrees |

The Lagrangians are compared at general radii, phases and derivatives, so that no term can be missing by accident. Where the paper drops constants or changes signs, the same is done to the reference value, as the footnotes of the paper describe.

## 5. The one correction

In (3.26) the coordinates depend on ξ = ασ₁ + βτ and η = γσ₂ + δτ. The time derivatives of the radii and phases then contribute to G₀₀. In the paper the kinetic term is −ω²r² only. It must be, in the bracket,

−Σ ((β∂_ξ r + δ∂_η r)² + r²(ω + β∂_ξ μ + δ∂_η μ)²),

where r, μ and ω have the index a. The later summary of the results [21] prints the Lagrangian with these terms. The reduced Lagrangian (3.27) contains these terms, with δ too, and agrees with the action. Nothing that follows is affected.

## 6. What Lean 4 certifies

**The theorems of membranes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| hamiltonian | The constraints give the Hamiltonian of the Neumann-Rosochatius system |
| second_constraint | The constraints give the relation of ω₁C₁ and ω₂C₂ |

**What is assumed.** The reduction of the action to the sums T, P, Q and W in the theorems is checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The integrability of the Neumann and Neumann-Rosochatius systems is taken from the literature.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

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
sh comparison/bozhilov/run.sh 0704.3082 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0704.3082_Neumann_Rosochatius/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0704.3082: 35 comparisons; printed form agrees in 34,
         differs in 1; of 1 corrected forms 1 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0704.3082
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| background | l = 2/3, R = 5/4, λ⁰ = 2/3, T₂ = 3/10, κ = 11/5: mp/0 in membranes.erl |
| ansatz | a = 3/5, b = 7/5, ω = 2/7, α = 4/5, β = 3/10, γ = 9/7: mp/0; δ = 2/9 in (3.26), (3.27) |
| radii, phases | general values: neumann_general/1; on the circle at the angle 1.1: neumann_reduced/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.26) membrane (5): Lagrangian -21.43686177 -21.64991909 DIFFERS
       corrected -21.64991909 agrees (1.0e-99)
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

The program is in the folder comparison/bozhilov [22]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

All five reductions, the constraints and the energy-charge relations are confirmed.

## References

[1] P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). <https://arxiv.org/abs/0704.3082>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] S. Frolov, A. A. Tseytlin. Multi-spin string solutions in AdS₅ × S⁵. Nucl. Phys. B668, 77 (2003). <https://arxiv.org/abs/hep-th/0304255>

[8] S. Frolov, A. A. Tseytlin. Rotating string solutions: AdS/CFT duality in non-supersymmetric sectors. Phys. Lett. B570, 96 (2003). <https://arxiv.org/abs/hep-th/0306143>

[9] N. Beisert, J. A. Minahan, M. Staudacher, K. Zarembo. Stringing Spins and Spinning Strings. JHEP 0309, 010 (2003). <https://arxiv.org/abs/hep-th/0306139>

[10] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[11] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[12] M. Kruczenski. Spiky strings and single trace operators in gauge theories. JHEP 0508, 014 (2005). <https://arxiv.org/abs/hep-th/0410226>

[13] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[14] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[15] P. Bozhilov, R. C. Rashkov. On the multi-spin magnon and spike solutions from membranes. Nucl. Phys. B794, 429 (2008). <https://arxiv.org/abs/0708.0325>

[16] C. Ahn, P. Bozhilov. Finite-size effects of Membranes on AdS₄ × S⁷. JHEP 0808, 054 (2008). <https://arxiv.org/abs/0807.0566>

[17] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[18] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[19] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[20] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[21] P. Bozhilov. Integrable systems from membranes on AdS₄ × S⁷. Fortsch. Phys. 56, 373 (2008). <https://arxiv.org/abs/0711.1524>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

