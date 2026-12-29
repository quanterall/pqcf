# Linear confinement and AdS/QCD recalculated: the soft wall of arXiv:hep-ph/0602229

Quanterall · 2026-12-30  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper arXiv:hep-ph/0602229 introduces the soft wall, a holographic model in which the squared masses of mesons grow linearly with the radial number and the spin. We recalculate its results with PQCF, an open library in Erlang and Rust. The squared masses 4(n + S) are confirmed for five spins and four levels each, to 19 digits, by a numerical solution that does not use the closed form. The decay constants of the rho mesons agree to 15 digits. The mass term of a field of spin S and the potential are confirmed algebraically. One formula has to be corrected: the distance of neighbouring levels in the classical limit, equation (18), is 2π divided by the integral, not π. As printed it gives 2 for the paper's own model, where the distance is 4. No result of the paper depends on it.

**Keywords:** holographic QCD, AdS/QCD, soft wall, linear confinement, rho mesons, Regge trajectories, PQCF, Lean 4, reproduction

## 1. Introduction

Holographic models describe mesons as waves in a space with a fifth dimension [1], [2], [3]. In the first models of QCD of this kind the fifth dimension ends at a wall [4], [5], [6]. The squared masses of highly excited mesons then grow as the square of the radial number n. A confining string would give a linear growth [7].

The paper [8] replaces the wall by a field, the dilaton, that grows as z² in the fifth coordinate z. This is the soft wall. Its spectrum is linear in n and in the spin S. The model has been the start of many others, among them [9] and [10]. We recalculate the formulas of the paper that can be evaluated.

## 2. What is compared

All masses are in units in which the dilaton is z².

- The squared masses of mesons with spin S, equation (27), of which equation (15) is the case S = 1.
- The decay constants of the ρ mesons, equation (17).
- The distance of neighbouring levels in the classical limit, equation (18).
- The mass term of a field of spin S in anti-de Sitter space, given in the text after equation (20).
- The potential of a meson of spin S, equation (26), and the behaviour of the scalar field at large z.

## 3. Method

The equation for the modes is brought to the form of a Schrödinger equation with the potential z² + 2(S − 1) + (S² − 1/4)/z². The program solves it from z = 0, where the solution is a power series, to z = 9, where the wave function is set to zero. It looks for the values of m² for which this is possible. The closed form is not used.

The decay constant follows from the second derivative of the normalised mode at z = 0. The integral of the squared wave function is accumulated along the solution. The integral of equation (18) is calculated between the turning points by a quadrature that allows the square roots at both ends [11].

The potential, the levels and the mass term are proved in Lean 4 [12], [13].

## 4. Results

### Masses

**Squared masses of mesons with spin S and radial number n.**

| spin S | n | calculated | 4(n + S) |
|---|---|---|---|
| 1 | 0 | 4.0000000000000000000e0 | 4 |
| 1 | 1 | 8.0000000000000000000e0 | 8 |
| 1 | 2 | 1.2000000000000000000e1 | 12 |
| 1 | 3 | 1.6000000000000000000e1 | 16 |
| 2 | 0 | 8.0000000000000000000e0 | 8 |
| 2 | 1 | 1.2000000000000000000e1 | 12 |
| 2 | 2 | 1.6000000000000000000e1 | 16 |
| 2 | 3 | 2.0000000000000000000e1 | 20 |
| 3 | 0 | 1.2000000000000000000e1 | 12 |
| 3 | 1 | 1.6000000000000000000e1 | 16 |
| 3 | 2 | 2.0000000000000000000e1 | 20 |
| 3 | 3 | 2.4000000000000000000e1 | 24 |
| 4 | 0 | 1.6000000000000000000e1 | 16 |
| 4 | 1 | 2.0000000000000000000e1 | 20 |
| 4 | 2 | 2.4000000000000000000e1 | 24 |
| 4 | 3 | 2.8000000000000000000e1 | 28 |
| 5 | 0 | 2.0000000000000000000e1 | 20 |
| 5 | 1 | 2.4000000000000000000e1 | 24 |
| 5 | 2 | 2.8000000000000000000e1 | 28 |
| 5 | 3 | 3.2000000000000000004e1 | 32 |

All 20 values agree with 4(n + S) to 19 digits. The value 32 differs by 4 in the 20th digit, probably because the calculation ends at z = 9.

### Decay constants

**Squared decay constants of the ρ mesons times the squared coupling of the five-dimensional theory.**

| n | calculated | 8(n + 1) | g5^2 F^2 / m^2 |
|---|---|---|---|
| 0 | 8.00000000000000e0 | 8 | 2.000000 |
| 1 | 1.60000000000000e1 | 16 | 2.000000 |
| 2 | 2.40000000000000e1 | 24 | 2.000000 |
| 3 | 3.20000000000000e1 | 32 | 2.000000 |

Equation (17) is confirmed. The ratio of decay constant and mass does not depend on n, as the paper notes.

### The distance of the levels

**Equation (18) for the ρ mesons at three values of m².**

| m² | integral | π / integral, as printed | 2π / integral | distance of the levels |
|---|---|---|---|---|
| 4 | 1.5707963268 | 2.00000000 | 4.00000000 | 4 |
| 20 | 1.5707963268 | 2.00000000 | 4.00000000 | 4 |
| 100 | 1.5707963268 | 2.00000000 | 4.00000000 | 4 |

Equation (18) of the paper gives the distance of neighbouring levels as π divided by the integral over the classical motion. For the paper's own potential this is 2 at every energy, but the levels have the distance 4. The correct numerator is 2π. It follows from the quantisation condition: the integral of the momentum between the turning points is π(n + 1/2) up to a constant, and its derivative with respect to m² is half of the integral in equation (18).

The paper uses the formula to argue that the distance is constant for a potential that grows as z². This argument needs only that the integral does not depend on the energy, which is right. The conclusion does not change.

### Algebraic statements

The potential (26) follows from the mode equation with B = z² + (2S − 1) log z. The mass term of a field of spin S in pure anti-de Sitter space is S² − S − 4, as stated. We derived it from the requirement that the action of the rescaled field has only derivatives. At large z the bounded solution for the scalar field is exp(−3/(4z²)), as stated.

## 5. Checks

- An earlier calculation in PQCF solved the case S = 1 by two methods, shooting and collocation, to 30 and 25 digits. Both agree with 4(n + 1).
- The Lean 4 certificate holographic_mesons.lean proves the potential, the levels, the mass term, the constant ratio and the factor two in equation (18) from the quantisation condition.

## 6. Limits

- The axial mesons are not calculated. The paper gives no numbers for them, because its simplest action does not determine the scalar field.
- The assumptions of the model are not tested here, only its formulas.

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
escript comparison/holographic/mesons.escript soft
```

This takes less than one minute. The output is stored in comparison/holographic/results/mesons_soft.md. There are no random numbers.

### One result in one command

This gives the first four squared masses of mesons with spin 2, which should be 8, 12, 16 and 20.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  Z = {sym, z}, S = 2,
  V = {add, [{pow, Z, 2}, 2 * (S - 1),
             {mul, [{rat, 4 * S * S - 1, 4}, {pow, Z, -2}]}]},
  {ok, E} = pq_ode:eigenvalues(V, z,
              #{right => {dirichlet, 9}, range => {1, 22}, grid => 40,
                digits => 12}),
  io:format("~p~n", [E]), halt().'
```

This prints (in one line):

```sh
["8.00000000000e0","1.20000000000e1","1.60000000000e1",
 "2.00000000000e1"]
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

The soft wall's spectrum and decay constants are confirmed. A reader who wants to use equation (18) for another potential should replace π by 2π.

## References

[1] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[2] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] J. Erlich, E. Katz, D. T. Son, M. A. Stephanov. QCD and a holographic model of hadrons. Phys. Rev. Lett. 95, 261602 (2005). <https://arxiv.org/abs/hep-ph/0501128>

[5] L. Da Rold, A. Pomarol. Chiral symmetry breaking from five dimensional spaces. Nucl. Phys. B 721, 79 (2005). <https://arxiv.org/abs/hep-ph/0501218>

[6] G. F. de Teramond, S. J. Brodsky. Hadronic spectrum of a holographic dual of QCD. Phys. Rev. Lett. 94, 201601 (2005). <https://arxiv.org/abs/hep-th/0501022>

[7] M. Shifman. Highly excited hadrons in QCD and beyond (2005). <https://arxiv.org/abs/hep-ph/0507246>

[8] A. Karch, E. Katz, D. T. Son, M. A. Stephanov. Linear confinement and AdS/QCD. Phys. Rev. D 74, 015005 (2006). <https://arxiv.org/abs/hep-ph/0602229>

[9] S. J. Brodsky, G. F. de Teramond. Hadronic spectra and light-front wavefunctions in holographic QCD. Phys. Rev. Lett. 96, 201601 (2006). <https://arxiv.org/abs/hep-ph/0602252>

[10] T. Gherghetta, J. I. Kapusta, T. M. Kelley. Chiral symmetry breaking in soft-wall AdS/QCD. Phys. Rev. D 79, 076003 (2009). <https://arxiv.org/abs/0902.1998>

[11] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[12] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[13] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[14] Quanterall. Holographic models: the programs and results. <https://github.com/quanterall/pqcf/tree/main/comparison/holographic>

