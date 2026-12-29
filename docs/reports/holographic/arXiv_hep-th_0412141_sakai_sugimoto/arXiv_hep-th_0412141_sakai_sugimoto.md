# Low energy hadron physics in holographic QCD recalculated: the numbers of arXiv:hep-th/0412141

Quanterall · 2026-12-30  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper arXiv:hep-th/0412141 derives the physics of light mesons from D8-branes in a background of D4-branes, the model of Sakai and Sugimoto. We recalculate its numbers with PQCF, an open library in Erlang and Rust. The squared masses of four vector and axial-vector mesons and of two scalar mesons agree with the published values, and we give them with 19 digits. The couplings of the ρ meson to itself and to two pions, the constant of the Skyrme term and the two combinations that test the relations of hidden local symmetry agree as well. Two printed numbers carry a rounding error because they were calculated from rounded values: the ratio of the squared masses of the a₁ and ρ mesons is 2.34, not 2.4, and the product of the two couplings is 0.71, not 0.72. The analytic prefactors are certified in Lean 4.

**Keywords:** holographic QCD, Sakai-Sugimoto model, D4-branes, D8-branes, vector mesons, scalar mesons, Skyrme model, KSRF relation, PQCF, Lean 4, reproduction

## 1. Introduction

String theory on a background of D4-branes describes a gauge theory that is similar to QCD at low energies [1]. It follows from the correspondence between gauge theory and gravity [2], [3], [4]. Quarks are added by further branes [5]. Earlier models with D6 or D7-branes describe mesons with massive quarks [6], [7], [8].

The paper [9] uses D8-branes and anti-D8-branes. They join in the inner part of the space, and this breaks the chiral symmetry as in QCD. Its continuation [10] and the work on baryons [11] are based on the same equations. We recalculate the numbers of the first paper.

## 2. What is compared

- The squared masses of vector and axial-vector mesons, equation (4.12), and of scalar mesons, equation (4.28), in units of the squared Kaluza-Klein mass.
- The three ratios of squared masses that the paper compares with experiment.
- The integrals for the coupling of three ρ mesons and of a ρ meson to two pions, equation (5.50).
- The constant b of the Skyrme term, equation (5.30).
- The combinations (5.73) and (5.75), which test two relations of hidden local symmetry, and the product (5.68).
- The analytic prefactors of the pion's decay constant, the Skyrme parameter, the couplings and the baryon mass.

## 3. Method

The mesons are the solutions of two linear equations in the coordinate Z along the D8-brane, (3.28) and (4.15). In the variable (1 + Z²)^(1/3) both equations have polynomial coefficients. The program expands the solution in a series at Z = 0 and at infinity, continues both to a common point and looks for the values for which they fit together. For the scalar mesons a power of the variable is split off first, which makes one exponent at infinity zero.

For the couplings the ρ meson's equation is integrated together with its norm and the two integrals, from Z = 0 and from infinity to Z = 1. The start at infinity uses the paper's expansion (4.10). The constant b is a single integral, calculated by quadrature [12].

## 4. Results

### Masses

**Squared masses of vector mesons (even) and axial-vector mesons (odd) in units of the squared Kaluza-Klein mass.**

| n | wave function | calculated | paper |
|---|---|---|---|
| 1 | even | 6.6931449224429295863e-1 | 0.67 |
| 2 | odd | 1.5687657513917250772e0 | 1.6 |
| 3 | even | 2.8743225269007461014e0 | 2.9 |
| 4 | odd | 4.5461022691556623188e0 | 4.5 |

**Squared masses of scalar mesons (even) and pseudoscalar mesons (odd).**

| n | wave function | calculated | paper |
|---|---|---|---|
| 1 | even | 3.2606352104728979342e0 | 3.3 |
| 2 | odd | 5.3100242842455943752e0 | 5.3 |
| 3 | even | 7.7383082603527368463e0 | not given |
| 4 | odd | 1.0535393883148086348e1 | not given |

All six published values agree. The third and fourth value for the scalar mesons are new.

### Ratios and couplings

**Ratios of masses, couplings and the constant of the Skyrme term.**

| quantity | calculated | paper |
|---|---|---|
| a₁ mass² / ρ mass² | 2.34384 | 2.4 |
| ρ(1450) mass² / ρ mass² | 4.29443 | 4.3 |
| a₀(1450) mass² / ρ mass² | 4.87160 | 4.9 |
| integral of three ρ mesons, I(v³) | 0.44660 | 0.45 |
| integral of a ρ meson and two pions, I(vπ²) | 1.57991 | 1.6 |
| I(v³) I(vπ²) | 0.70558 | 0.72 |
| π λ₁ I(vπ²)² / 4, two in the KSRF relation | 1.31215 | 1.3 |
| π λ₁ I(vπ²) / (8 I(v³)), one for a universal coupling | 0.92984 | 0.93 |
| constant b of the Skyrme term | 15.25328 | 15.25 |

Two numbers differ in the last digit. The paper calculates the ratio of the a₁ and ρ mesons from the rounded values 1.6 and 0.67 and finds 2.4. The exact ratio is 2.34. The experimental value quoted in the paper is 2.51, so the model is 7 % below experiment, not 4 %. In the same way the product of the two couplings is 0.72 from the rounded values 0.45 and 1.6, but 0.71 from the exact ones.

The two combinations of the couplings, 1.31 and 0.930, agree with the paper. The first one should be 2 if the relation of Kawarabayashi, Suzuki, Riazuddin and Fayyazuddin [13], [14] held, the second one should be 1 for a universal coupling.

### Analytic prefactors

We derived the prefactors again from the tension of the D8-brane and the parameters of the background. They agree with equations (5.32), (5.33), (5.44), (5.45) and (5.101). The coefficients of the expansions at infinity, (4.10) and (4.26), follow from the recursions in the paper.

## 5. Checks

- An earlier calculation in PQCF gave the vector and axial-vector mesons with 25 digits. An independent calculation with SciPy agrees to 11 digits for the first four.
- The two halves of the ρ meson's wave function, from Z = 0 and from infinity, fit together at Z = 1 within the 16 digits of the comparison.
- A run with 20 digits instead of 14 for the couplings gave the same table.
- The Lean 4 certificate holographic_mesons.lean [15], [16] proves both expansions, the prefactors of the decay constant, of the Skyrme parameter and of the baryon mass, and the combination (5.73).

## 6. Limits

- The fermions of the appendix, the anomaly terms and the mass of the η′ meson are not recalculated.
- The identification of the calculated states with measured mesons is taken from the paper.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No other input is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 3dfc2fd
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### The commands

```sh
escript comparison/holographic/mesons.escript sakai
```

This takes about half a minute. The output is stored in comparison/holographic/results/mesons_sakai.md. There are no random numbers.

### One result in one command

This calculates the constant b of the Skyrme term, equation (5.30), with Z = tan t.

```sh
cat > b.erl <<'END'
-module(b).
-export([main/0]).
main() ->
    T = {v, t}, Half = pq_mp:ldexp(pq_mp:pi(140), -1),
    F = {'*', {'^', {f, cos, [T]}, {-4, 3}},
              {'^', {'-', {'/', {'*', pi, pi}, 4}, {'*', T, T}}, 2}},
    B = pq_mpk:integrate(F, t, #{}, 0, Half, [], 80),
    io:format("~s~n", [pq_mp:to_string(pq_mp:ldexp(B, 1), 15)]).
END
erlc b.erl
erl -noshell -pa _build/default/lib/pq/ebin -eval 'b:main(), halt().'
```

This prints:

```sh
1.52532760332396e1
```

### The Lean 4 certificate

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    holographic_mesons.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The programs and the stored output are in the folder comparison/holographic [17].

## 8. Conclusion

The numbers of the model of Sakai and Sugimoto are confirmed. Only two values that were calculated from rounded numbers change: 2.34 instead of 2.4 for the ratio of the squared masses of the a₁ and ρ mesons, and 0.71 instead of 0.72 for the product of the couplings.

## References

[1] E. Witten. Anti-de Sitter space, thermal phase transition, and confinement in gauge theories. Adv. Theor. Math. Phys. 2, 505 (1998). <https://arxiv.org/abs/hep-th/9803131>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[4] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[5] A. Karch, E. Katz. Adding flavor to AdS/CFT. JHEP 0206, 043 (2002). <https://arxiv.org/abs/hep-th/0205236>

[6] M. Kruczenski, D. Mateos, R. C. Myers, D. J. Winters. Meson Spectroscopy in AdS/CFT with Flavour. JHEP 0307, 049 (2003). <https://arxiv.org/abs/hep-th/0304032>

[7] M. Kruczenski, D. Mateos, R. C. Myers, D. J. Winters. Towards a holographic dual of large-N QCD. JHEP 0405, 041 (2004). <https://arxiv.org/abs/hep-th/0311270>

[8] J. Babington, J. Erdmenger, N. Evans, Z. Guralnik, I. Kirsch. Chiral symmetry breaking and pions in non-supersymmetric gauge/gravity duals. Phys. Rev. D 69, 066007 (2004). <https://arxiv.org/abs/hep-th/0306018>

[9] T. Sakai, S. Sugimoto. Low energy hadron physics in holographic QCD. Prog. Theor. Phys. 113, 843 (2005). <https://arxiv.org/abs/hep-th/0412141>

[10] T. Sakai, S. Sugimoto. More on a holographic dual of QCD. Prog. Theor. Phys. 114, 1083 (2005). <https://arxiv.org/abs/hep-th/0507073>

[11] H. Hata, T. Sakai, S. Sugimoto, S. Yamato. Baryons from instantons in holographic QCD. Prog. Theor. Phys. 117, 1157 (2007). <https://arxiv.org/abs/hep-th/0701280>

[12] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[13] K. Kawarabayashi, M. Suzuki. Partially conserved axial-vector current and the decays of vector mesons. Phys. Rev. Lett. 16, 255 (1966). <https://doi.org/10.1103/PhysRevLett.16.255>

[14] Riazuddin, Fayyazuddin. Algebra of current components and decay widths of ρ and K* mesons. Phys. Rev. 147, 1071 (1966). <https://doi.org/10.1103/PhysRev.147.1071>

[15] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[16] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[17] Quanterall. Holographic models: the programs and results. <https://github.com/quanterall/pqcf/tree/main/comparison/holographic>

