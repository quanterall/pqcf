# QCD and a holographic model of hadrons recalculated: the table of arXiv:hep-ph/0501128

Quanterall · 2026-12-30  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper arXiv:hep-ph/0501128 describes the lightest mesons by a holographic model with three free parameters and compares seven observables with experiment. We solve the equations of the model again with PQCF, an open library in Erlang and Rust, and repeat both fits. Thirteen of the fourteen values in the paper's table are confirmed; three of them are the input of the first fit. The exception is the mass of the a₁ meson in model A, 1358 MeV instead of 1363 MeV. The pion's decay constant depends on a cutoff that the text does not mention: the formula of the paper has a part that grows with the logarithm of the cutoff when the quarks have a mass. The published values 92.4 and 84.0 MeV belong to a cutoff of 10⁻¹⁰ per MeV. The pion's own equations give 91.98 and 83.49 MeV without a cutoff.

**Keywords:** holographic QCD, AdS/QCD, hard wall, chiral symmetry, pion decay constant, rho meson, a1 meson, PQCF, Lean 4, reproduction

## 1. Introduction

Holographic models describe mesons as waves in a space with a fifth dimension [1], [2], [3]. Quarks are added by fields in this space [4], [5]. The paper [6] and, at the same time, [7] built such a model for QCD from the symmetries alone. The fifth dimension z ends at a wall z = z_m. The model has three free parameters: the position of the wall, the quark mass m_q and the quark condensate σ. It is the starting point of the soft wall [8] and of many extensions, for example [9], [10].

The paper determines the parameters in two ways. Model A is a fit to the masses of the pion and the ρ meson and to the pion's decay constant. Model B is a fit to all seven observables. We solve the equations again and repeat both fits.

## 2. What is compared

- Table II of the paper: the masses of the pion, the ρ and the a₁ meson, three decay constants and the coupling of a ρ meson to two pions, for models A and B.
- The parameters of the two fits.
- The rms errors, 15 % for model A and 9 % for model B.
- The relation between the pion's mass and decay constant, equation (19).

## 3. Method

All equations are written in the variable u = z/z_m and integrated over the logarithm of u with a method of high order, from the wall towards u = 0. The program uses 14 digits. A run with 20 digits gave the same tables.

- The ρ meson is a Bessel function. Its mass is 2.4048/z_m.
- The a₁ meson is the solution of equation (16) that vanishes at u = 0.
- The pion is the solution of equations (17) and (18), without the approximation of a small pion mass. The program looks for the mass for which π − φ vanishes at u = 0.
- The coupling of the ρ meson to two pions is the integral (22) over these solutions.
- The pion's decay constant is calculated in two ways: from equation (20), as in the paper, and from the pion's own solution.

The fits minimise the sum of the squared relative differences, as the paper's definition of the rms error suggests.

## 4. Results

### The table of the paper

**Table II with the parameters printed in the paper; masses and decay constants in MeV.**

| observable | measured | A, paper | A, calculated | B, paper | B, calculated |
|---|---|---|---|---|---|
| pion mass | 139.6 | 139.6 | 139.59 | 141 | 141.15 |
| ρ mass | 775.8 | 775.8 | 776.76 | 832 | 832.07 |
| a₁ mass | 1230 | 1363 | 1358.2 | 1220 | 1219.5 |
| f_π, eq. (20) | 92.4 | 92.4 | 92.43 | 84.0 | 84.00 |
| F_ρ^(1/2) | 345 | 329 | 329.8 | 353 | 353.3 |
| F_a₁^(1/2) | 433 | 486 | 485.8 | 440 | 441.0 |
| g_ρππ | 6.03 | 4.48 | 4.485 | 5.29 | 5.283 |

With one exception every value agrees within the last printed digits, if one allows for the rounding of the printed parameters. In model A the value 1/z_m = 323 MeV gives 776.8 MeV for the ρ meson, while the fit was made to 775.8 MeV.

The exception is the mass of the a₁ meson in model A. We find 1358 MeV, the paper has 1363 MeV. The rounding of the parameters does not explain this. The paper's value would need a condensate of about (328 MeV)³, and then the pion's decay constant would not be 92.4 MeV. An independent calculation with SciPy also gives 1358.2 MeV. We do not know the reason. Model B agrees.

### The fits

**Table II with the parameters of our own fits.**

| observable | measured | A, paper | A, calculated | B, paper | B, calculated |
|---|---|---|---|---|---|
| pion mass | 139.6 | 139.6 | 139.60 | 141 | 140.02 |
| ρ mass | 775.8 | 775.8 | 775.80 | 832 | 826.06 |
| a₁ mass | 1230 | 1363 | 1358.0 | 1220 | 1212.3 |
| f_π, eq. (20) | 92.4 | 92.4 | 92.40 | 84.0 | 83.50 |
| F_ρ^(1/2) | 345 | 329 | 329.4 | 353 | 350.7 |
| F_a₁^(1/2) | 433 | 486 | 485.8 | 440 | 438.2 |
| g_ρππ | 6.03 | 4.48 | 4.480 | 5.29 | 5.277 |

**Parameters and rms errors of our own fits. The paper has 323, 2.29 and 327 MeV for model A and 346, 2.3 and 308 MeV for model B.**

| model | 1/z_m | m_q | σ^(1/3) | rms error, paper | from the paper's table | calculated |
|---|---|---|---|---|---|---|
| A | 322.60 | 2.2921 | 326.85 | 15 % | 15.4 % | 15.3 % |
| B | 343.50 | 2.2798 | 306.08 | 9 % | 8.6 % | 8.6 % |

Model A is confirmed: all three parameters agree with the printed ones after rounding.

For model B our minimum is at slightly different parameters, 343.5, 2.28 and 306.1 MeV. The rms error at the minimum is 8.6 %, with the paper's parameters 8.7 %. The minimum is flat, so both describe the data equally well.

### The pion's decay constant

**The pion's decay constant in MeV with the printed parameters.**

| definition | A | B |
|---|---|---|
| eq. (20), no quark mass | 90.903 | 82.255 |
| eq. (20), cutoff 10⁻⁴ / MeV | 92.107 | 83.614 |
| eq. (20), cutoff 10⁻⁶ / MeV | 92.166 | 83.706 |
| eq. (20), cutoff 10⁻⁸ / MeV | 92.297 | 83.852 |
| eq. (20), cutoff 10⁻¹⁰ / MeV | 92.427 | 83.997 |
| eq. (20), cutoff 10⁻¹² / MeV | 92.558 | 84.142 |
| pion's own equations, no cutoff | 91.975 | 83.494 |
| paper | 92.4 | 84.0 |

Equation (20) takes the decay constant from the solution of the axial equation at zero momentum near z = 0. Without quark mass this has a limit. With a quark mass the solution has a part proportional to m_q² log z, and the result grows without limit when the cutoff is made smaller, by 0.07 MeV for each factor of ten.

The paper's values agree with a cutoff of 10⁻¹⁰ per MeV. The text does not mention a cutoff value. The LaTeX source of the paper has this number in a sentence that was commented out, with the remark that the results are within 0.1 % of the limit of a vanishing cutoff. For the decay constant this limit does not exist. The effect is of second order in the quark mass, which the paper says it neglects.

The pion's own equations give a decay constant without a cutoff: 91.98 MeV for model A and 83.49 MeV for model B, 0.5 to 0.6 % below the published values.

### The pion's mass

**The pion's mass in MeV with the printed parameters.**

| method | A | B |
|---|---|---|
| pion's own equations | 139.585 | 141.146 |
| Gell-Mann-Oakes-Renner relation, f_π of eq. (20) | 136.916 | 138.020 |
| the same, f_π of the pion's own equations | 137.589 | 138.851 |
| paper | 139.6 | 141 |

The published masses agree with the exact solutions of the pion's equations. The relation of Gell-Mann, Oakes and Renner [11], equation (19), holds in the limit of a small quark mass. With the printed parameters it gives a mass that is 1.4 to 2.2 % smaller.

## 5. Checks

- The mass and the decay constant of the a₁ meson agree with an earlier program in PQCF that uses another form of the equation and another solver. The mass also agrees with SciPy.
- The value of equation (20) without quark mass, 90.903 and 82.255 MeV, agrees with a power series and with SciPy.
- The rms errors that follow from the paper's own table are 15.4 % and 8.6 %, in agreement with the printed 15 % and 9 %. This is certified in Lean 4 [12], [13], together with the identity behind the pion's norm.

## 6. Limits

- The measured values are those quoted in the paper of 2005. We did not replace them by newer ones.
- The model's own accuracy is not tested. The paper expects corrections from terms that it neglects, in particular for the coupling of the ρ meson to pions.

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
escript comparison/holographic/mesons.escript hard
escript comparison/holographic/mesons.escript fit
```

The first command takes less than half a minute, the second about one minute. The output is stored in comparison/holographic/results as mesons_hard.md and mesons_fit.md.

**Input parameters, in MeV.**

| parameter | model A | model B |
|---|---|---|
| 1/z_m | 323 | 346 |
| m_q | 2.29 | 2.3 |
| σ^(1/3) | 327 | 308 |

The coupling of the five-dimensional theory is 2π. The cutoff for equation (20) is 10⁻¹⁰ per MeV, for the other quantities 10⁻⁹ z_m. There are no random numbers.

### One result in one command

This gives the pion's decay constant of model A from equation (20) for three cutoffs per MeV.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  M = 2.29 / 323, S = math:pow(327 / 323, 3), U = {sym, u},
  H = {add, [M, {mul, [S, {pow, U, 2}]}]},
  F = [U, {mul, [{pow, U, 2}, {sym, y}]},
       {mul, [4, {pow, {const, pi}, 2}, {pow, H, 2}, {sym, a}]}],
  [begin
     {ok, [_, A, Y]} = pq_jet:integrate(F, x, [u, a, y], 0, [1, 1, 0],
                         math:log(323 * C), #{digits => 14}),
     R = -pq_mp:to_float(Y) / pq_mp:to_float(A),
     io:format("~p ~.3f~n", [C, 323 * math:sqrt(R) / 2 / math:pi()])
   end || C <- [1.0e-8, 1.0e-10, 1.0e-12]], halt().'
```

This prints:

```sh
1.0e-8 92.297
1.0e-10 92.427
1.0e-12 92.558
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

The programs and the stored output are in the folder comparison/holographic [14].

## 8. Conclusion

The holographic model of the paper is reproduced, including the pion's equations and the two fits. A reader of the table should know two things. The mass of the a₁ meson in model A is 1358 MeV, not 1363 MeV. And the pion's decay constant contains a small part that depends on the cutoff, about 0.5 % for the published numbers.

## References

[1] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[2] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] A. Karch, E. Katz. Adding flavor to AdS/CFT. JHEP 0206, 043 (2002). <https://arxiv.org/abs/hep-th/0205236>

[5] D. T. Son, M. A. Stephanov. QCD and dimensional deconstruction. Phys. Rev. D 69, 065020 (2004). <https://arxiv.org/abs/hep-ph/0304182>

[6] J. Erlich, E. Katz, D. T. Son, M. A. Stephanov. QCD and a holographic model of hadrons. Phys. Rev. Lett. 95, 261602 (2005). <https://arxiv.org/abs/hep-ph/0501128>

[7] L. Da Rold, A. Pomarol. Chiral symmetry breaking from five dimensional spaces. Nucl. Phys. B 721, 79 (2005). <https://arxiv.org/abs/hep-ph/0501218>

[8] A. Karch, E. Katz, D. T. Son, M. A. Stephanov. Linear confinement and AdS/QCD. Phys. Rev. D 74, 015005 (2006). <https://arxiv.org/abs/hep-ph/0602229>

[9] E. Katz, A. Lewandowski, M. D. Schwartz. Tensor mesons in AdS/QCD. Phys. Rev. D 74, 086004 (2006). <https://arxiv.org/abs/hep-ph/0510388>

[10] L. Da Rold, A. Pomarol. The scalar and pseudoscalar sector in a five-dimensional approach to chiral symmetry breaking. JHEP 0601, 157 (2006). <https://arxiv.org/abs/hep-ph/0510268>

[11] M. Gell-Mann, R. J. Oakes, B. Renner. Behavior of current divergences under SU(3) × SU(3). Phys. Rev. 175, 2195 (1968). <https://doi.org/10.1103/PhysRev.175.2195>

[12] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[13] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[14] Quanterall. Holographic models: the programs and results. <https://github.com/quanterall/pqcf/tree/main/comparison/holographic>

