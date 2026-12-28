# Probe branes and mirage cosmology, recalculated and checked with Lean 4: the formulas of hep-th/0206253

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the dynamics of probe branes in background fields that are not constant, and its use in mirage cosmology, published by Bozhilov [1]. The reference values are computed in PQCF from one Lagrangian for the membrane and the D2-brane, in a background without any special form. Of 45 formulas compared, 43 agree with the paper, among them all results for p-branes, the first integrals and the four metrics on the brane. The other two show one mistake in the D-brane action without a square root: it must contain det(G(ij) + F(ij)) and not det G(ij). The two differ when the total field along the brane is not zero, and then the potentials and one component of the metric change. The central steps are also proved in Lean 4.

**Keywords:** probe branes, D-branes, mirage cosmology, Dirac-Born-Infeld action, effective potential, induced metric, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In mirage cosmology, our universe is a brane that moves in a fixed background of higher dimension [2] [3]. Its motion appears to an observer on the brane as cosmic expansion, without any matter there. This was studied for many backgrounds [4] [5] [6] [7], also for universes that contract and expand again [8], and with small perturbations [9]. For cosmology in string theory see [10].

The paper [1] derives the motion of such a brane in general background fields. It uses actions without a square root, for p-branes and for Dp-branes. Such actions for D-branes were introduced in [11] [12]. The results are an effective potential and an effective gauge field, the first integrals of the motion, and the metric on the brane. A later paper extends the method to more general solutions [13].

## 2. What is compared

- **Compared**: the action for p-branes, its constraints and equations of motion; in static and in rotated gauge, the reduced Lagrangian, the constraints, the energy, the potential, the gauge field and the equations of motion; the solution τ(X), the equation for a diagonal metric and the first integrals; the action for D-branes, its reduction and its potentials in both gauges; all four metrics on the brane in Section 4.
- **Not compared**: the first two actions for p-branes and the Friedmann equation, which are quoted as known.
- **Signs**: we take the upper sign of ±. The paper writes the potential as V = −U.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The membrane (p = 2) and the D2-brane have one Lagrangian here, a function of three tangent vectors and the multipliers. The momenta, the energy and the constraints are its derivatives, and the equations of motion its Euler-Lagrange equations.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [14]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric, of the 2-form b and of the 3-form are nonzero polynomials in the other two, with rational coefficients. The constant field F has three nonzero components. The index sums of the paper are written out by the file einstein.py.

**The multipliers.** They are arbitrary numbers in most rows, so that a formula is tested as an identity, and not only on solutions. For the comparison with the actions of Nambu-Goto and Dirac-Born-Infeld, we solve the constraints for them.

**Lean 4** [15] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [16] and were checked with lean-check [17].

## 4. Results

43 of the 45 comparisons agree with the paper as printed. The other two have a corrected form that agrees.

**S.: section without equation numbers. For zeros, the printed side is the claim. The potentials are compared for arbitrary multipliers and velocities. **

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.2 | p-brane Lagrangian, multipliers eliminated: Nambu-Goto | −20.120927 | −20.120927 | agrees |
| S.2 | constraint of λ⁰ | −7.1008179 | −7.1008179 | agrees |
| S.2 | constraint of λ¹ | −2.7405983 | −2.7405983 | agrees |
| S.2 | equation of motion of X¹ | −1.0280022 | −1.0280022 | agrees |
| S.3 | D-brane Lagrangian, multipliers eliminated, F₁₂ = 0 | −14.587661 | −14.587661 | agrees |
| S.3 | the same, F₁₂ ≠ 0: Dirac-Born-Infeld | −14.458376 | −14.846902 | differs |
| S.3.1 | static gauge potential on a Dirac-Born-Infeld motion | −1.5911656 | −1.4632081 | differs |
| S.2.1 | p-brane, static: reduced Lagrangian | −3.0757175 | −3.0757175 | agrees |
| S.2.1 | p-brane, static: constraint of λ⁰ | −0.62985225 | −0.62985225 | agrees |
| S.2.1 | p-brane, static: constraint of λ¹ | −0.11864773 | −0.11864773 | agrees |
| S.2.1 | p-brane, static: conserved energy | 6.6498833 | 6.6498833 | agrees |
| S.2.1 | p-brane, static: energy by the momentum of τ | −4.3257659 | −4.3257659 | agrees |
| S.2.1 | p-brane, static: effective potential | −3.4648567 | −3.4648567 | agrees |
| S.2.1 | p-brane, static: effective gauge field 𝒜₁ | 0.49189342 | 0.49189342 | agrees |
| S.2.1 | p-brane, static: effective gauge field 𝒜₂ | 0.44808736 | 0.44808736 | agrees |
| S.2.1 | p-brane, static: equation of motion of X¹ | 2.5475945 | 2.5475945 | agrees |
| S.2.1 | p-brane, static: equation of motion of X² | 0.16986308 | 0.16986308 | agrees |
| S.3.1 | D-brane, static: reduced Lagrangian | −2.5129737 | −2.5129737 | agrees |
| S.3.1 | D-brane, static: effective potential | −1.5558336 | −1.5558336 | agrees |
| S.3.1 | D-brane, static: effective gauge field 𝒜₁ | 0.3401644 | 0.3401644 | agrees |
| S.3.1 | D-brane, static: effective gauge field 𝒜₂ | −0.29674682 | −0.29674682 | agrees |
| S.3.1 | D-brane, static: equation of motion of X¹ | 2.7892525 | 2.7892525 | agrees |
| S.3.1 | D-brane, static: equation of motion of X² | 0.5345766 | 0.5345766 | agrees |
| S.2.2 | p-brane, linear: reduced Lagrangian | −24.594566 | −24.594566 | agrees |
| S.2.2 | p-brane, linear: constraint of λ⁰ | 10.799947 | 10.799947 | agrees |
| S.2.2 | p-brane, linear: constraint of λ¹ | −0.73604547 | −0.73604547 | agrees |
| S.2.2 | p-brane, linear: energy by the momentum of τ | −13.514861 | −13.514861 | agrees |
| S.2.2 | p-brane, linear: effective potential | 3.1624731 | 3.1624731 | agrees |
| S.2.2 | p-brane, linear: effective gauge field 𝒜₁ | −0.71188663 | −0.71188663 | agrees |
| S.2.2 | p-brane, linear: effective gauge field 𝒜₂ | −0.37986812 | −0.37986812 | agrees |
| S.2.2 | p-brane, linear: equation of motion of X¹ | 2.8935829 | 2.8935829 | agrees |
| S.2.2 | p-brane, linear: equation of motion of X² | 5.1802198 | 5.1802198 | agrees |
| S.3.2 | D-brane, linear: effective potential | 8.3197026 | 8.3197026 | agrees |
| S.2.1 | τ as a function of one coordinate | 1.1212238 | 1.1212238 | agrees |
| S.2.1 | equation of motion for a diagonal metric | 0 | 0 | agrees |
| S.2.1 | first integrals on the effective constraint | −3.32298 | −3.32298 | agrees |
| S.2.1 | first integral, by the shifted velocity Z(r) | 4.5180346 | 4.5180346 | agrees |
| S.4 | p-brane, static gauge: induced metric G₀₀ | −1.0177031 | −1.0177031 | agrees |
| S.4 | p-brane, static gauge: induced metric G₀₁ | 0.82336105 | 0.82336105 | agrees |
| S.4 | D-brane, static gauge: induced metric G₀₀ | −2.9267263 | −2.9267263 | agrees |
| S.4 | D-brane, static gauge: induced metric G₀₁ | 0.42102869 | 0.42102869 | agrees |
| S.4 | p-brane, rotated gauge: induced metric G₀₀ | −15.992156 | −15.992156 | agrees |
| S.4 | p-brane, rotated gauge: induced metric G₀₁ | 3.3115708 | 3.3115708 | agrees |
| S.4 | D-brane, rotated gauge: induced metric G₀₀ | −21.149385 | −21.149385 | agrees |
| S.4 | D-brane, rotated gauge: induced metric G₀₁ | 2.458578 | 2.458578 | agrees |

## 5. The correction

**The determinant in the D-brane action.** The paper replaces the Dirac-Born-Infeld action by one without a square root. It contains the multipliers λ⁰, λ(i), κ(i) and the term

(2λ⁰T)² det G(ij), printed.

We solve the constraints for the multipliers and insert them. The result agrees with the Dirac-Born-Infeld Lagrangian if the total field F(ij) = b(ij) + 2πα′F°(ij) along the brane vanishes. Otherwise it does not. The right term is

(2λ⁰T)² det(G(ij) + F(ij)).

With it, both Lagrangians agree. For p = 2, this adds (2λ⁰T F₁₂)².

The reason holds for every p. The constraints of λ and κ can be written with the matrix M(ij) = G(ij) + F(ij):

G(0j) + F(0j) = (λ(i) + κ(i)) M(ij), G(0j) − F(0j) = (λ(i) − κ(i)) M(ji).

Then det(G(mn) + F(mn)) is det M times the bracket that also stands in the constraint of λ⁰. So the determinant of M appears, and not that of G(ij). For a D-string (p = 1), F(ij) is zero and nothing changes.

**What this changes.** Every later formula for D-branes follows correctly from the printed action. To describe a brane with the Dirac-Born-Infeld action, det(G(ij)) must be replaced by det(G(ij) + F(ij)) in all of them, in Sections 3 and 4. The table shows this for the potential in static gauge. We take a motion, compute the multipliers and the energy from the Dirac-Born-Infeld Lagrangian, and compare g(ab)V(a)V(b), where V is the velocity, with the potential. The gauge fields 𝒜 and the constraints of λ(i) and κ(i) stay the same.

For the metrics in Section 4, this concerns G₀₀ on a D-brane, in both gauges. The expansion rate of the universe on the brane depends on it. The components G(0j) do not change.

## 6. One condition

**Coordinates that are kept fixed.** The solution τ(X) has one varying coordinate X(a), and all others are constant. The equations of motion of the constant coordinates must hold too. They require, for every b ≠ a,

∂(b)(g(aa) V) = −2 g(aa) (∂(a)𝒜(b) − ∂(b)𝒜(a)) dX(a)/dτ.

If the background depends on X(a) only, and 𝒜(b) is constant, this holds. That is the usual case in mirage cosmology, where the fields depend on one radial coordinate. Lean proves the condition, there with U = −V.

## 7. What Lean 4 certifies

**The theorems of probe_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| lapse_eliminated | λ⁰ eliminated: the Lagrangian becomes −T√(−AG) |
| born_infeld_determinant | λ, κ eliminated: det(G + F) has the factor det(G(ij) + F(ij)) |
| printed_determinant | The printed term with det G(ij) is right only for F₁₂ = 0 |
| kappa_inserted | The constraint of κ inserted into that of λ⁰ |
| energy_by_momentum | The energy as the momentum of τ, on the constraints |
| diagonal_equation | The equation of motion for a diagonal metric |
| fixed_coordinate | The condition under which a coordinate stays constant |
| first_integral_r | The first integral of Y(r) from the others and the constraint |
| complete_square | The same as a complete square |

**What is assumed.** The index sums in the generic background and the metrics of Section 4 are checked numerically and not in Lean.

## 8. Limitations

- Agreement shows that a formula follows from the action of the brane. We do not ask if the background fields solve the equations of supergravity.
- We calculate for p = 2 only. For a universe with three dimensions, p = 3 is needed. The formulas have the same form for all p, and so does the argument for the determinant.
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
ls comparison/bozhilov/probe_branes.erl examples/lean/certificates/probe_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0206253 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0206253_mirage_branes/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0206253: 45 comparisons; printed form agrees in 43,
         differs in 2; of 2 corrected forms 2 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0206253
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1, bmn/1 in m2_branes.erl, bmn/1 in strings_b.erl; x¹, x² = 3/7, 5/9 |
| multipliers | λ⁰, λ¹, λ² = 2/3, 3/10, −2/5; κ¹, κ² = 1/4, 5/7: par/1 |
| constants | T = 3/8; e(aΦ) = 7/5; F₀₁, F₀₂, F₁₂ = 2/9, −1/3, 4/7; πα′ = 3/5: par/1, pal/0 |
| velocities, accelerations | vd/1, acc/1 |
| vectors Λ₀, Λ₁, Λ₂ | lam/1 |
| fields of Section 2 | polynomials at τ, ξ¹, ξ² = 1/2, 1/3, 1/4: xf/1, q0/0 |
| diagonal metric | three coordinates: dgg/1, dgu/1, dga/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.3 the same, F_12 not zero: Dirac-Born-Infeld
       -14.45837619 -14.84690160 DIFFERS
       corrected -14.84690160 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  probe_branes.lean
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

The results for p-branes are right in both gauges, with the first integrals and the metrics on the brane. The D-brane action needs the determinant of G(ij) + F(ij) in place of that of G(ij), unless the total field along the brane vanishes. The potentials and the time component of the metric on a D-brane change accordingly.

## References

[1] P. Bozhilov. Probe Branes Dynamics in Nonconstant Background Fields (2002). <https://arxiv.org/abs/hep-th/0206253>

[2] A. Kehagias, E. Kiritsis. Mirage Cosmology. JHEP 9911 (1999) 022. <https://arxiv.org/abs/hep-th/9910174>

[3] E. Kiritsis. Supergravity, D-brane Probes and thermal super Yang-Mills: a comparison. JHEP 9910, 010 (1999). <https://arxiv.org/abs/hep-th/9906206>

[4] E. Papantonopoulos, I. Pappa. Type 0 Brane Inflation from Mirage Cosmology. Mod.Phys.Lett. A15 (2000) 2145-2152. <https://arxiv.org/abs/hep-th/0001183>

[5] D. Youm. Brane Cosmology in the Background of D-Brane with NS B Field. Phys.Rev. D63 (2001) 125019. <https://arxiv.org/abs/hep-th/0011024>

[6] J. Y. Kim. Mirage Cosmology in M-theory. Phys.Lett. B548 (2002) 1-8. <https://arxiv.org/abs/hep-th/0203084>

[7] P. Brax, D. A. Steer. Non-BPS Brane Cosmology. JHEP 0205, 016 (2002). <https://arxiv.org/abs/hep-th/0204120>

[8] S. Kachru, L. McAllister. Bouncing Brane Cosmologies from Warped String Compactifications. JHEP 0303, 018 (2003). <https://arxiv.org/abs/hep-th/0205209>

[9] T. Boehm, D. A. Steer. Perturbations on a moving D3-brane and mirage cosmology. Phys.Rev. D66 (2002) 063510. <https://arxiv.org/abs/hep-th/0206147>

[10] J. E. Lidsey, D. Wands, E. J. Copeland. Superstring Cosmology. Phys. Rept. 337, 343 (2000). <https://arxiv.org/abs/hep-th/9909061>

[11] M. Abou Zeid, C. M. Hull. Intrinsic Geometry of D-Branes. Phys.Lett. B404 (1997) 264-270. <https://arxiv.org/abs/hep-th/9704021>

[12] U. Lindström, R. von Unge. A Picture of D-branes at Strong Coupling. Phys.Lett. B403 (1997) 233-238. <https://arxiv.org/abs/hep-th/9704051>

[13] P. Bozhilov. Probe Branes Dynamics: Exact Solutions in General Backgrounds. Nucl.Phys. B656 (2003) 199-225. <https://arxiv.org/abs/hep-th/0211181>

[14] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[15] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[16] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[17] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[18] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

