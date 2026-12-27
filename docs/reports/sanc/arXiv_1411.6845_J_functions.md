# The subtracted box functions for the production of Wγ by quarks recalculated: the J functions of arXiv:1411.6845

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the functions J with subtracted singularities, which [1] introduces for the box diagrams of the production of a W boson and a photon by quarks. PQCF evaluates the paper's closed forms at arbitrary precision and, independently, the box and triangle integrals with small quark masses. All 30 numbers of the paper's three tables are confirmed, those from SANC to 10 digits or better. Where the paper's comparison with LoopTools agrees to 7 or 8 digits only, the difference is of the size that quark masses of about 10⁻⁵ GeV cause. One relation is printed with a wrong sign, and the rows of one table belong to the other of its two topologies, in the convention of the other tables. Neither affects the closed forms.

**Keywords:** one-loop integrals, box diagrams, infrared divergences, mass singularities, SANC, LoopTools, PQCF, reproduction

## 1. Introduction

One-loop corrections to a scattering process contain box integrals. When a photon is exchanged between two external charged particles, the box is infrared divergent, and with nearly massless quarks it also has large logarithms of the quark mass. Both cancel in the final result. A program is more stable if they are removed analytically before any number is calculated.

The SANC system [2] does this with auxiliary functions J. They were introduced for the decay of a top quark [3] and for the crossed processes with a W boson and a photon [4]. The paper treats the annihilation of an up quark and a down antiquark into Wγ, and compares its results with the library LoopTools [5].

The general theory of such integrals is described in [6, 7, 8]. Other public programs for them are OneLOop [9] and Collier [10]. They are not used here.

## 2. What is compared

- **Compared**: the three tables of the paper, 30 numbers in each of two columns, SANC and LoopTools; the closed forms for the topologies T1, T2 and T6; the paper's formulas for the three triangles of T2.
- **Not compared**: the topologies T3, T4 and T6′ separately, since they follow from the others by exchanging two invariants; the cross section for Wγ production, for which the paper has no numbers.

## 3. Method

The paper uses Q² = −s, T² = −t and U² = −u. For massless quarks T² and U² are (s − M²)(1 − cos θ)/2 and (s − M²)(1 + cos θ)/2, with M the mass of the W boson.

**Closed forms.** The paper gives each subtracted function as a short sum of logarithms and dilogarithms. PQCF evaluates them with 120 bits, about 36 digits. The imaginary parts are worked out by hand from the paper's prescription for the sign of the small imaginary term.

**Boxes and triangles.** The definition of each function contains a box, an infrared divergent triangle and two or three finite triangles. PQCF combines the box and the divergent triangle into one integral, in which the photon's mass drops out. For a box with a photon between lines of masses a and b, and a third line of mass c, this is

**The finite part of a box with a soft photon.**

| symbol | meaning |
|---|---|
| J | integral over v from 0 to 1 of 1/R₀ · [ log(c² − p²) − ½ log(R₀ c²) − (e/2) · I ] |
| R₀ | (1 − v)² a² + v² b² + v (1 − v)(a² + b² − s_ab), a quadratic function of v |
| e | (1 − v)(a² + c² − s_ac) + v (b² + c² − s_bc), a linear function of v |
| I | a logarithm or an arctangent of R₀, e and c² |
| p² | the invariant mass squared that flows through the third line when the photon has zero momentum |

Above the threshold R₀ has two zeros. The bracket is finite there; its values at both are subtracted and integrated in closed form. The remaining integral is done by the tanh-sinh rule in arbitrary-precision arithmetic, written in Rust. An Erlang version of the same formulas gives the same digits.

The quarks have the mass 10⁻⁶ GeV in this second calculation. It therefore differs from the massless closed form by small terms, which are visible in the last column of the tables.

## 4. Results

Each row gives its values in units of the power of ten shown. "Off" is the relative difference from PQCF's closed form. A number printed with 12 digits can be off by up to 5·10⁻¹² by rounding alone.

**The function for topology T2, in the unit times GeV⁻², W mass 80 GeV.**

| cos θ, s/GeV² | part | unit | SANC | LoopTools | PQCF, closed form | SANC off | LoopTools off | boxes off |
|---|---|---|---|---|---|---|---|---|
| −0.999, 10⁴ | Re | 10⁻⁸ | 6.53638473617 | 6.53638447452 | 6.53638473616751 | 3.8e-13 | 4.0e-8 | 4.7e-10 |
| −0.999, 10⁴ | Im | 10⁻⁷ | −1.13107515511 | −1.13107515739 | −1.13107515511046 | 4.1e-13 | 2.0e-9 | 1.7e-11 |
| −0.999, 10⁶ | Re | 10⁻¹¹ | 3.89750326994 | 3.89750340292 | 3.89750327007013 | 3.3e-11 | 3.4e-8 | 9.2e-11 |
| −0.999, 10⁶ | Im | 10⁻⁹ | −3.12226209474 | −3.12226209489 | −3.12226209474430 | 1.4e-12 | 4.7e-11 | 9.5e-14 |
| 0, 10⁴ | Re | 10⁻⁵ | 9.73334338213 | 9.73334338175 | 9.73334338212687 | 3.2e-13 | 3.9e-11 | 4.8e-13 |
| 0, 10⁴ | Im | 10⁻⁴ | −1.24690402239 | −1.24690402239 | −1.24690402238562 | 3.5e-12 | 3.5e-12 | 1.3e-14 |
| 0, 10⁶ | Re | 10⁻⁷ | 5.48800329682 | 5.48800329683 | 5.48800329681933 | 1.2e-13 | 1.9e-12 | 8.0e-15 |
| 0, 10⁶ | Im | 10⁻⁶ | −4.31508792787 | −4.31508792787 | −4.31508792786517 | 1.1e-12 | 1.1e-12 | 9.7e-17 |
| 0.999, 10⁴ | Re | 10⁻⁴ | 8.28985241530 | 8.28985239959 | 8.28985241530530 | 6.4e-13 | 1.9e-9 | 2.7e-11 |
| 0.999, 10⁴ | Im | 10⁻⁴ | −2.80233766861 | −2.80233766861 | −2.80233766860929 | 2.5e-13 | 2.5e-13 | 2.7e-15 |
| 0.999, 10⁶ | Re | 10⁻⁵ | 5.40166075955 | 5.40166075954 | 5.40166075955111 | 2.1e-13 | 2.1e-12 | 2.2e-14 |
| 0.999, 10⁶ | Im | 10⁻⁵ | −3.12695141375 | −3.12695141375 | −3.12695141375222 | 7.1e-13 | 7.1e-13 | 4.6e-16 |

**The function for topology T6, in the unit times GeV⁻², W mass 80 GeV. The rows are explained below.**

| cos θ, s/GeV² | part | unit | SANC | LoopTools | PQCF, closed form | SANC off | LoopTools off | boxes off |
|---|---|---|---|---|---|---|---|---|
| −0.999, 10⁴ | Re | 10⁻⁴ | −2.86644118212 | −2.86644118211 | −2.86644118212065 | 2.3e-13 | 3.7e-12 | 1.6e-13 |
| −0.999, 10⁶ | Re | 10⁻³ | −2.43416713242 | −2.43416713242 | −2.43416713241998 | 9.3e-15 | 9.3e-15 | 6.9e-15 |
| 0, 10⁴ | Re | 10⁻⁵ | −8.41693567906 | −8.41693567907 | −8.41693567906977 | 1.2e-12 | 2.7e-14 | 5.6e-13 |
| 0, 10⁶ | Re | 10⁻⁵ | 3.76366826830 | 3.76366826830 | 3.76366826830187 | 5.0e-13 | 5.0e-13 | 5.9e-16 |
| 0.999, 10⁴ | Re | 10⁻³ | 1.40586637158 | 1.40586637160 | 1.40586637158345 | 2.5e-12 | 1.2e-11 | 1.5e-11 |
| 0.999, 10⁶ | Re | 10⁻³ | 1.12954414152 | 1.12954414152 | 1.12954414152781 | 6.9e-12 | 6.9e-12 | 9.3e-15 |

**The function for topology T1, in the unit times GeV⁻², W mass 80.4 GeV.**

| cos θ, s/GeV² | part | unit | SANC | LoopTools | PQCF, closed form | SANC off | LoopTools off | boxes off |
|---|---|---|---|---|---|---|---|---|
| −0.999, 10⁴ | Re | 10⁻⁴ | 1.85671149365 | 1.85671149365 | 1.85671149364785 | 1.2e-12 | 1.2e-12 | 1.0e-15 |
| −0.999, 10⁴ | Im | 10⁻⁴ | 2.50678493204 | 2.50678493205 | 2.50678493204377 | 1.5e-12 | 2.5e-12 | 7.5e-15 |
| −0.999, 10⁶ | Re | 10⁻⁵ | 1.42521459789 | 1.42521459789 | 1.42521459789409 | 2.9e-12 | 2.9e-12 | 4.3e-16 |
| −0.999, 10⁶ | Im | 10⁻⁸ | 9.82990632508 | 9.82990632508 | 9.82990632507979 | 2.1e-14 | 2.1e-14 | 4.0e-15 |
| 0, 10⁴ | Re | 10⁻⁴ | 2.36366656601 | 2.36366656601 | 2.36366656600867 | 5.6e-13 | 5.6e-13 | 8.7e-16 |
| 0, 10⁴ | Im | 10⁻⁴ | 3.69642886168 | 3.69642886168 | 3.69642886168292 | 7.9e-13 | 7.9e-13 | 4.7e-15 |
| 0, 10⁶ | Re | 10⁻⁵ | 3.20290753820 | 3.20290753820 | 3.20290753819563 | 1.4e-12 | 1.4e-12 | 3.9e-16 |
| 0, 10⁶ | Im | 10⁻⁶ | −6.95783750976 | −6.95783750976 | −6.95783750975598 | 5.8e-13 | 5.8e-13 | 1.5e-16 |
| 0.999, 10⁴ | Re | 10⁻⁴ | 3.27769575491 | 3.27769575491 | 3.27769575490900 | 3.1e-13 | 3.1e-13 | 4.5e-16 |
| 0.999, 10⁴ | Im | 10⁻⁴ | 5.99387751646 | 5.99387751646 | 5.99387751646148 | 2.5e-13 | 2.5e-13 | 1.2e-15 |
| 0.999, 10⁶ | Re | 10⁻³ | −1.50514580606 | −1.50514580606 | −1.50514580606219 | 1.5e-12 | 1.5e-12 | 2.1e-15 |
| 0.999, 10⁶ | Im | 10⁻³ | 2.22442249799 | 2.22442249799 | 2.22442249799432 | 1.9e-12 | 1.9e-12 | 9.0e-16 |

**SANC's column** agrees with the closed form to all printed digits for 26 of the 30 values. Three more differ by one unit of the last digit. The remaining one, the real part for T2 at cos θ = −0.999 and s = 10⁶ GeV², is off by 13 units, a relative difference of 3·10⁻¹¹. The terms of the closed form cancel almost completely there, so this is the size expected from a calculation with 16 digits.

**LoopTools' column** agrees equally well for T1 and nearly so for T6. For T2 it is off by up to 4·10⁻⁸. We repeated our calculation from the boxes with quarks of mass 10⁻⁵ GeV instead of 10⁻⁶:

**The real part for T2 at s = 10⁴ GeV².**

| cos θ | LoopTools | PQCF, quark mass 10⁻⁵ GeV | PQCF, massless |
|---|---|---|---|
| −0.999 | 6.53638447·10⁻⁸ | 6.53638450·10⁻⁸ | 6.53638474·10⁻⁸ |
| 0 | 9.73334338175·10⁻⁵ | 9.73334338177·10⁻⁵ | 9.73334338213·10⁻⁵ |
| 0.999 | 8.28985239959·10⁻⁴ | 8.28985239958·10⁻⁴ | 8.28985241531·10⁻⁴ |

So the difference between the two columns is explained at this energy, if the comparison was made with quark masses of about 10⁻⁵ GeV. The paper does not state the masses, so this is our inference. At s = 10⁶ GeV² and cos θ = −0.999 LoopTools is off by more than this effect.

## 5. Two corrections

**A sign.** The paper solves the definition of the subtracted function for T2 for the box, in order to separate the electromagnetic part of the correction from the weak one. There the function J must enter with a plus sign; a minus is printed. The definition itself is right, since our boxes agree with it and with the closed form. The certificate states that the printed relation holds only if J is zero.

**The rows of the second table.** With T² = (s − M²)(1 − cos θ)/2, the tables for T2 and T1 have the values of these functions. The table for T6 then has the value for cos θ = −0.999 in the row for 0.999, and the other way round. Its rows are those of T6′. With the opposite definition of the angle, T6 would be right, and the other two tables would belong to T4 and T3. The paper itself says that the rows are exchanged between the members of each pair; only the common convention is missing. The PQCF values in our table follow the rows as printed.

## 6. How the calculation is checked

- The closed forms and the boxes with small quark masses are independent. They agree to between 5·10⁻¹⁰ and 10⁻¹⁶, and the differences shrink with the square of the quark mass.
- The integral for the soft photon agrees with PQCF's general box function, for a small photon mass, up to a difference of the order of that mass.
- The dilogarithm is tested at its known values, among them the golden ratio.
- The formulas in the paper for the three finite triangles of T2 agree with PQCF's triangles to about 12 digits at one point.
- Lean 4, a proof assistant [11], checks the algebra on which the program relies, for all values of the variables: the denominator and its discriminant, the logarithm in the form without cancellation, the subtraction of the two poles, the corrected sign and the exchange of the invariants [12]. It does not certify the integrals or the dilogarithms.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- Only real masses and the kinematics of the annihilation channel are covered by the closed forms in PQCF.

## 8. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is recommended: if it is installed, rebar3 compile also builds the fast library. Without it a warning is printed and the digits are the same. No SANC program or LoopTools is needed. The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 74d5b53
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation, from the paper except for the last two lines.**

| quantity | value |
|---|---|
| squared energy s | 10⁴ and 10⁶ GeV² |
| cos θ | −0.999, 0 and 0.999 |
| mass of the W boson | 80 GeV for T2 and T6, 80.4 GeV for T1 |
| quark mass in the closed forms | 0 |
| quark mass in the boxes | 10⁻⁶ GeV (our choice) |
| precision | 120 bits for the closed forms, 60 bits for the integrals |

### The commands

**All tables**

```sh
escript comparison/sanc/jfun.escript
```

This takes about 15 seconds with Rust on 20 processors, and 30 seconds without. The output is stored in comparison/sanc/results/jfun.md.

**The boxes with heavier quarks.** The argument is the negative decimal logarithm of the squared quark mass in GeV²; the default is 12. The last column then has the differences for a quark mass of 10⁻⁵ GeV:

```sh
escript comparison/sanc/jfun.escript 10
```

### Another energy or mass

The function for T2 at s = 40000 GeV² and T² = 8000 GeV², in both ways. All arguments are exact: integers, or fractions written {N, D}. P is the precision in bits.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  S = 40000, T = 8000, M = 6400, P = 100,
  Show = fun(N, {Re, Im}) -> io:format("~s ~s ~s~n",
      [N, pq_mp:to_string(Re, 20), pq_mp:to_string(Im, 20)]) end,
  Show("closed form", pq_jfun:t2(S, T, M, P)),
  Show("from boxes ", pq_jfun:boxes(t2, S, T, M, {1, 1000000000000}, 60)),
  halt().'
```

This prints the real and the imaginary part:

```sh
closed form 8.0983500465263804273e-5 -1.6048060268886600206e-4
from boxes  8.0983500465260818873e-5 -1.6048060268886617724e-4
```

The functions t1 and t6 are called in the same way; t6 has the arguments T², U² and M².

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    jfun.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [13].

## 9. Conclusion

The closed forms of the paper and all numbers in its tables are confirmed by an independent calculation. The two corrections concern a printed sign and the labels of the rows of one table.

## References

[1] D. Bardin, L. Kalinovskaya, E. Uglov, W. von Schlippe. J functions for the process ud→WA. arXiv preprint (2014). <https://arxiv.org/abs/1411.6845>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[3] D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. SANCnews: top decays in QCD and EW sectors. Phys. Part. Nucl. Lett. 7, 72 (2010). <https://arxiv.org/abs/0903.1533>

[4] D. Bardin, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. J_AW,WA functions in Passarino-Veltman reduction. Phys. Atom. Nucl. 73, 2048 (2010). <https://arxiv.org/abs/0912.3893>

[5] T. Hahn, M. Perez-Victoria. Automatized One-Loop Calculations in 4 and D dimensions. Comput.Phys.Commun.118:153-165 (1999). <https://arxiv.org/abs/hep-ph/9807565>

[6] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[7] R. K. Ellis, G. Zanderighi. Scalar one-loop integrals for QCD. JHEP 0802, 002 (2008). <https://arxiv.org/abs/0712.1851>

[8] A. Denner, S. Dittmaier. Scalar one-loop 4-point integrals. Nucl.Phys.B844:199-242 (2011). <https://arxiv.org/abs/1005.2076>

[9] A. van Hameren. OneLOop: for the evaluation of one-loop scalar functions. Comput. Phys. Commun. 182, 2427 (2011). <https://arxiv.org/abs/1007.4716>

[10] A. Denner, S. Dittmaier, L. Hofer. Collier: a fortran-based Complex One-Loop LIbrary in Extended Regularizations. Comput. Phys. Commun. 212, 220 (2017). <https://arxiv.org/abs/1604.06792>

[11] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[12] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[13] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

