# Electroweak corrections to Z production by polarized protons: SANC's asymmetries recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The SANC group calculated one-loop electroweak corrections to p p → l⁻l⁺ with longitudinally polarized protons at 500 GeV. We recalculate all curves of the asymmetries A_L and A_LL and of the cross sections for each helicity with PQCF, an open library in Erlang and Rust. The cross sections at the lowest order agree within about 0.1 per cent, the relative corrections within 0.04 percentage points on average. The figures belong to the Gμ scheme, not to α(0) as stated, their A_L has the opposite sign to its printed definition, and the names of the two leptons are exchanged. We also show that the absorption of photons into polarized densities needs a term for quarks whose helicity is flipped. It is too small to be seen in the figures.

**Keywords:** SANC, ReneSANCe, polarized protons, Drell-Yan, Z boson, RHIC, spin asymmetry, electroweak corrections, PQCF, Lean 4, reproduction

## 1. Introduction

Collisions of polarized protons show how the spin of the proton is shared by its quarks and antiquarks. W and Z bosons are useful for this, because they couple differently to quarks of the two helicities. The collider RHIC has measured such asymmetries [1].

The paper [2] reviews the electroweak corrections to p p → l⁻l⁺ in the SANC system [3]. Its only results are three curves: the relative correction of the single-spin asymmetry. They come from the longer paper [4] of the same group, which has 18 more figures from the generator ReneSANCe [5]. We recalculate the curves of both.

## 2. What is compared

- **Compared**: at 500 GeV, over the rapidity of the lepton pair and the pseudorapidities of both leptons: the asymmetries A_L and A_LL at the lowest order and with the correction, the cross sections of the four combinations of the protons' helicities and without polarization, and their relative corrections. All curves are read from the coordinates in the figure files.
- **Not compared**: the corrections of higher order, photons from the protons and other subjects that [2] describes without numbers. Neither paper has a table of results.

## 3. Method

### The quantities

With σ(+−) for a first proton of helicity + and a second one of helicity −, and so on, the papers define

- σ = (σ(++) + σ(+−) + σ(−+) + σ(−−)) / 4,
- Δσ_L = (σ(++) + σ(+−) − σ(−+) − σ(−−)) / 4 and A_L = Δσ_L / σ,
- Δσ_LL = (σ(++) − σ(+−) − σ(−+) + σ(−−)) / 4 and A_LL = Δσ_LL / σ.

The parton densities are NNPDF2.3 [6] without polarization and NNPDFpol1.1 [7] for the differences of the helicities.

### The correction

The calculation extends that of our report on [5]: the complete one-loop electroweak correction with one real photon, all lepton masses and cuts. The helicities of the quark and the antiquark are now kept apart, in the loops [8] and in the squares of the amplitudes with a photon. The event loop is written in Rust.

### Photons parallel to a quark

A photon parallel to a quark gives a logarithm of the quark's mass. It belongs to the parton densities and is subtracted in the MS-bar scheme [9]. [2] prints one formula for this, for densities without polarization.

For the differences of the helicities the formula needs one more term. A photon can flip the helicity of a light quark. The probability has no logarithm, but it does not vanish with the mass [10]: it is α Q² / (2π) (1 − z), where z is the part of the momentum that the quark keeps. The sum of the helicities contains this part once, their difference with the opposite sign. The kernel for the difference is therefore smaller by 2 (1 − z).

A test shows that the term is needed. If every quark and antiquark has the helicity of its proton, protons of equal helicity cannot produce a Z boson or a virtual photon. With the additional term the corrected cross section σ(++) is zero within the errors, without it it is not. We compare with the papers without the term, as they print it, and give its size.

## 4. Results

### Setup of the figures

**Lowest order in pb. The last three columns are the helicities of the protons as in the figures; the two mixed ones are equal.**

| scheme | scale | without polarization | ++ | +− | −− |
|---|---|---|---|---|---|
| Gμ | M_Z | 6.0469 ± 0.0001 | 6.2832 | 6.3896 | 5.1252 |
| α(0) | M_Z | 5.6263 ± 0.0001 | 5.8461 | 5.9451 | 4.7687 |
| Gμ | mass of the pair | 6.0668 ± 0.0001 | 6.3028 | 6.4096 | 5.1451 |
| figures, rapidity |  | 6.0495 | 6.2834 | 6.3921 | 5.1304 |
| figures, eta, called mu+ |  | 6.0495 | 6.2834 | 6.3920 | 5.1304 |
| figures, eta, called mu− |  | 6.0496 | 6.2835 | 6.3920 | 5.1304 |

- **Scheme**: [4] says that the scheme is α(0). The figures belong to the scheme Gμ. The cross sections differ by 7 per cent.
- **Scale**: the densities are taken at the scale M_Z. With the mass of the lepton pair the cross section is 0.3 per cent larger. The papers name the scale only as M.
- **Densities**: the text of the papers does not name them; we found the sets by trial. With NNPDF3.0 the total is 6.042 pb and A_L is 5 per cent larger than in the figures, with NNPDF4.0 the total is 6.380 pb. The set NNPDF2.3 gives 6.047 pb and A_L within 0.5 per cent. These numbers come from the part lowest with the other files.

### Two conventions

- **Sign of A_L**: with the definition above our A_L is negative and that of the figures positive, of the same size. The Z boson couples more strongly to quarks of helicity −, and in a proton of helicity + the up quarks mostly have helicity +, so that σ(++) + σ(+−) is the smaller part. The figures therefore count the helicity with the opposite sign. We reverse the sign of our A_L in all tables. A_LL does not change.
- **Names of the leptons**: the figures named μ⁺ agree with our μ⁻ and the other way round. With the names of the figures the differences of A_L would be about fifty times larger. We found the same exchange in the paper on ReneSANCe [5] and checked our names there with a separate integral.

### Lowest order

**Asymmetries at the lowest order: means and roots of the mean squares of the differences, weighted with the cross section.**

| variable | A_L, figure minus PQCF | rms | A_LL, figure minus PQCF | rms | rms of A_L with the leptons' names of the figures |
|---|---|---|---|---|---|
| rapidity | −0.00021 | 0.00056 | 0.00013 | 0.00015 | 0.00056 |
| eta, called mu+ | −0.00014 | 0.00039 | 0.00007 | 0.00021 | 0.01746 |
| eta, called mu− | −0.00018 | 0.00028 | 0.00007 | 0.00022 | 0.01664 |

**Asymmetries at the lowest order over the rapidity of the pair, every third bin.**

| rapidity | A_L, PQCF, sign reversed | A_L, figure | A_LL, PQCF | A_LL, figure |
|---|---|---|---|---|
| −1.45 | 0.0012 | 0.0012 | −0.0102 | −0.0102 |
| −1.15 | 0.0064 | 0.0064 | −0.0263 | −0.0263 |
| −0.85 | 0.0190 | 0.0189 | −0.0427 | −0.0426 |
| −0.55 | 0.0307 | 0.0307 | −0.0579 | −0.0578 |
| −0.25 | 0.0362 | 0.0362 | −0.0672 | −0.0671 |
| 0.05 | 0.0351 | 0.0350 | −0.0692 | −0.0689 |
| 0.35 | 0.0389 | 0.0388 | −0.0650 | −0.0647 |
| 0.65 | 0.0633 | 0.0630 | −0.0532 | −0.0531 |
| 0.95 | 0.1258 | 0.1251 | −0.0372 | −0.0370 |
| 1.25 | 0.2460 | 0.2430 | −0.0209 | −0.0207 |

### Correction to the cross sections

**Correction to the total cross section and to the polarized sums. The last row is the sum over the bins of the figures.**

| coupling of the correction | kernel for polarized quarks | σ, per cent | Δσ_L, per cent | Δσ_LL, per cent |
|---|---|---|---|---|
| α(0) | as printed | −4.126 ± 0.002 | −11.209 ± 0.007 | −4.318 ± 0.003 |
| Gμ | as printed | −4.278 ± 0.002 | −11.621 ± 0.007 | −4.476 ± 0.003 |
| α(0) | with the flip of the helicity | −4.126 ± 0.002 | −11.196 ± 0.007 | −4.300 ± 0.003 |
| figures |  | −4.097 |  |  |

The correction without polarization agrees with the figures within 0.03 percentage points. The term with the flipped helicity changes the polarized sums by less than 0.02 percentage points.

**Figure minus PQCF for two couplings of the correction: mean and root of the mean square (rms) over the bins, weighted with the cross section. δ in percentage points, asymmetries in units of 0.001. The last column is our mean statistical error in a bin.**

| curve | variable | mean, α(0) | rms, α(0) | mean, Gμ | rms, Gμ | error |
|---|---|---|---|---|---|---|
| δ(00) | rapidity | 0.030 | 0.114 | 0.182 | 0.213 | 0.045 |
| δ(00) | eta, called mu+ | 0.014 | 0.189 | 0.160 | 0.243 | 0.147 |
| δ(00) | eta, called mu− | 0.032 | 0.191 | 0.183 | 0.269 | 0.128 |
| δ(++) | rapidity | 0.017 | 0.122 | 0.192 | 0.228 | 0.042 |
| δ(++) | eta, called mu+ | −0.005 | 0.177 | 0.160 | 0.226 | 0.142 |
| δ(++) | eta, called mu− | 0.014 | 0.154 | 0.189 | 0.252 | 0.117 |
| δ(+−) | rapidity | 0.035 | 0.123 | 0.186 | 0.220 | 0.049 |
| δ(+−) | eta, called mu+ | 0.018 | 0.209 | 0.164 | 0.269 | 0.173 |
| δ(+−) | eta, called mu− | 0.035 | 0.181 | 0.187 | 0.268 | 0.141 |
| δ(−+) | rapidity | 0.032 | 0.132 | 0.183 | 0.223 | 0.044 |
| δ(−+) | eta, called mu+ | 0.014 | 0.202 | 0.161 | 0.257 | 0.137 |
| δ(−+) | eta, called mu− | 0.033 | 0.174 | 0.185 | 0.260 | 0.124 |
| δ(−−) | rapidity | 0.032 | 0.133 | 0.153 | 0.206 | 0.052 |
| δ(−−) | eta, called mu+ | 0.023 | 0.190 | 0.143 | 0.241 | 0.173 |
| δ(−−) | eta, called mu− | 0.040 | 0.143 | 0.161 | 0.217 | 0.152 |
| A_L, corrected minus lowest | rapidity | −0.062 | 0.213 | 0.076 | 0.180 | 0.053 |
| A_L, corrected minus lowest | eta, called mu+ | −0.083 | 0.294 | 0.036 | 0.242 | 0.130 |
| A_L, corrected minus lowest | eta, called mu− | −0.078 | 0.202 | 0.059 | 0.243 | 0.112 |
| A_LL, corrected minus lowest | rapidity | −0.035 | 0.085 | −0.039 | 0.087 | 0.004 |
| A_LL, corrected minus lowest | eta, called mu+ | −0.047 | 0.132 | −0.058 | 0.135 | 0.017 |
| A_LL, corrected minus lowest | eta, called mu− | −0.038 | 0.096 | −0.040 | 0.098 | 0.021 |

With α(0) as the coupling of the correction the mean differences of the 15 curves δ are at most 0.04 percentage points. With the coupling of the scheme Gμ they are 0.14 to 0.19, all with the same sign. The correction is therefore calculated with α(0), also in the scheme Gμ. The changes of A_L and A_LL agree within 0.0001 on average.

**Correction without polarization over the rapidity of the pair, in per cent.**

| rapidity | PQCF | error | figure |
|---|---|---|---|
| −1.45 | −2.68 | 0.05 | −2.31 |
| −1.15 | −3.78 | 0.06 | −3.97 |
| −0.85 | −4.11 | 0.02 | −3.92 |
| −0.55 | −4.16 | 0.03 | −3.97 |
| −0.25 | −4.19 | 0.05 | −4.10 |
| 0.05 | −4.26 | 0.04 | −4.29 |
| 0.35 | −4.27 | 0.05 | −4.22 |
| 0.65 | −4.14 | 0.04 | −4.14 |
| 0.95 | −3.99 | 0.04 | −4.11 |
| 1.25 | −3.61 | 0.04 | −3.58 |

**The same over the pseudorapidity of the lepton that the figures call μ⁺, every fifth bin.**

| eta | PQCF | error | figure |
|---|---|---|---|
| −2.45 | −17.94 | 0.33 | −20.00 |
| −1.95 | −13.37 | 0.17 | −12.95 |
| −1.45 | −9.11 | 0.10 | −9.01 |
| −0.95 | −5.12 | 0.07 | −5.17 |
| −0.45 | −1.94 | 0.05 | −2.08 |
| 0.05 | −0.71 | 0.09 | −0.86 |
| 0.55 | −2.28 | 0.06 | −2.40 |
| 1.05 | −5.95 | 0.13 | −5.92 |
| 1.55 | −9.68 | 0.08 | −10.12 |
| 2.05 | −13.89 | 0.32 | −13.93 |

### Correction to the asymmetry

These are the three curves of [2].

**Relative correction of A_L over the rapidity of the pair, in per cent.**

| rapidity | PQCF | error | figure |
|---|---|---|---|
| −1.45 | 11.26 | 0.56 | 22.78 |
| −1.25 | 15.35 | 0.21 | 13.96 |
| −1.05 | 5.20 | 0.17 | 5.86 |
| −0.85 | 1.68 | 0.06 | 2.23 |
| −0.65 | −0.15 | 0.03 | 0.12 |
| −0.45 | −1.71 | 0.02 | −1.87 |
| −0.25 | −3.68 | 0.03 | −3.90 |
| −0.05 | −6.65 | 0.04 | −6.84 |
| 0.15 | −10.39 | 0.07 | −10.51 |
| 0.35 | −13.38 | 0.12 | −13.54 |
| 0.55 | −13.22 | 0.08 | −13.56 |
| 0.75 | −11.26 | 0.13 | −11.33 |
| 0.95 | −8.24 | 0.08 | −8.53 |
| 1.15 | −6.12 | 0.05 | −6.42 |
| 1.35 | −3.60 | 0.10 | −4.24 |

**The same over the pseudorapidity of the lepton that the figures call μ⁺, every fifth bin.**

| eta | PQCF | error | figure |
|---|---|---|---|
| −2.45 | 2456.57 | 205.03 | 100.00 |
| −1.95 | 13.90 | 0.59 | 15.13 |
| −1.45 | 6.27 | 0.20 | 6.88 |
| −0.95 | 2.26 | 0.13 | 1.98 |
| −0.45 | −1.21 | 0.08 | −1.14 |
| 0.05 | −4.36 | 0.12 | −4.21 |
| 0.55 | −7.44 | 0.10 | −7.91 |
| 1.05 | −11.56 | 0.11 | −11.31 |
| 1.55 | −11.58 | 0.17 | −12.15 |
| 2.05 | −8.84 | 0.26 | −9.87 |

**The same for the lepton that the figures call μ⁻.**

| eta | PQCF | error | figure |
|---|---|---|---|
| −2.45 | −8.59 | 0.75 | −8.30 |
| −1.95 | −10.08 | 0.27 | −8.25 |
| −1.45 | −9.71 | 0.18 | −9.51 |
| −0.95 | −9.79 | 0.24 | −9.45 |
| −0.45 | −11.75 | 0.21 | −11.68 |
| 0.05 | −10.66 | 0.13 | −11.12 |
| 0.55 | −7.80 | 0.07 | −7.93 |
| 1.05 | −2.98 | 0.18 | −3.55 |
| 1.55 | 3.12 | 0.15 | 2.57 |
| 2.05 | 3.98 | 0.21 | 3.36 |

The curves agree in sign, size and shape. In a few bins near the edges A_L itself is close to zero, about 0.001 or less, and its relative correction means little: in the first bin of the rapidity 11 per cent and 23 per cent are a difference of 0.0001 in A_L, and in the first bin of the second table A_L goes through zero, so that the figure stops at 100 per cent. In the table from the rapidity −0.45 upwards the figure is on average 0.25 percentage points below our numbers, a change of A_L by about 0.0001. We did not find the reason.

## 5. How the calculation is checked

- Without polarization the program gives the results of our earlier program for [5]. This is a unit test, like the next three.
- The quarks' mass drops out of all three sums.
- With quarks and antiquarks of the helicity of their proton σ(++) vanishes, at the lowest order and with photons.
- The weak corrections of the two helicities average to the known one without polarization.
- In Rust: the squares for the four pairs of helicities add up to the whole, and a soft photon leaves the ratio of the helicities unchanged.
- Lean 4, a proof assistant [11], checks six statements [12]: the relations between the sums and the four cross sections, the products of polarized densities, the kernel with a flipped helicity, the case of equal helicities at the lowest order, the relative correction of an asymmetry, and that an asymmetry lies between −1 and 1. It does not certify the integration or the loop diagrams.

## 6. Limitations

- Scheme, scale, densities and conventions are inferred from the numbers and not confirmed by the authors.
- The points are read from figures. The errors of the figures are not printed; over the rapidity they are about 0.1 percentage points in δ, estimated from the scatter of the points.
- The polarized densities have large uncertainties, which are not studied here. Corrections of the strong interaction [13] [14] are not included, as in the figures.
- The term with the flipped helicity is derived and tested here; whether ReneSANCe contains it cannot be seen from the figures.
- ReneSANCe was not run.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No SANC program is needed. The parton densities are two files from the LHAPDF server [15]; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout dc94b45
rebar3 compile
for f in NNPDF23_nlo_as_0119 NNPDFpol11_100; do
  curl -LO https://lhapdfsets.web.cern.ch/current/$f.tar.gz
  tar xzf $f.tar.gz
done
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| quantity | value |
|---|---|
| energy | two protons, 500 GeV in all |
| Fermi constant | 1.1663787 / 100 000 GeV⁻², scheme Gμ |
| coupling of the photons | 1/137.035999084 |
| W and Z boson, mass | 80.379 and 91.1876 GeV |
| Z boson, width | 2.4952 GeV, fixed |
| Higgs boson and top quark, mass | 125.25 and 172.76 GeV |
| quarks u, d, s, c, b, mass | 0.066, 0.066, 0.15, 1.67, 4.78 GeV |
| electron, muon, tau, mass | 0.51099895 MeV, 0.1056583745, 1.77686 GeV |
| parton densities | NNPDF23_nlo_as_0119 and NNPDFpol11_100, member 0 |
| scale of the densities | 91.1876 GeV |
| cuts | pT of both leptons above 25 GeV, pseudorapidities below 2.5, mass of the pair above 50 GeV |

**Numerical parameters.**

| quantity | value |
|---|---|
| points for each shift | lowest order 200 000, correction 1 500 000 |
| random shifts | 8, seed 1 |
| least energy of a hard photon | 0.0001 of half the partons' energy |
| mass of the quarks in the subtraction | 0.7 GeV |

### The commands

**All results**

```sh
P=NNPDF23_nlo_as_0119/NNPDF23_nlo_as_0119_0000.dat
Q=NNPDFpol11_100/NNPDFpol11_100_0000.dat
escript comparison/sanc/sanc_polarized.escript $P $Q
```

This took about 10 to 15 minutes on a busy computer with 20 cores. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/sanc_polarized.md.

**One part**

```sh
escript comparison/sanc/sanc_polarized.escript $P $Q lowest
escript comparison/sanc/sanc_polarized.escript $P $Q correction 100000
```

The first takes less than a minute. The number after correction is that of the points for each shift; with 100 000 the errors are about 4 times larger.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  N = lists:duplicate(4, lists:duplicate(4, [0.0])),
  R = pq_dy_zpol:run(#{scheme => gmu, scale => 91.1876,
    pdf => "NNPDF23_nlo_as_0119/NNPDF23_nlo_as_0119_0000.dat",
    polarized => "NNPDFpol11_100/NNPDFpol11_100_0000.dat",
    gf => 1.1663787e-5, mw => 80.379, pt => {25.0, 25.0},
    eta => {2.5, 2.5}, mass => 50.0, points => 100000,
    tables => {[3.0, 5.0, 7.0, 9.0], N, N}}),
  #{none := #{born := {A, _}}, first := #{born := {B, _}},
    both := #{born := {C, _}}} = R,
  io:format("~.3f pb, A_L ~.4f, A_LL ~.4f~n",
    [A, B / A, C / A]), halt().'
```

This prints

```sh
6.047 pb, A_L -0.0479, A_LL -0.0567
```

This is the lowest order. The option tables with zeros leaves out the loops; without it they are calculated, which takes some minutes. The option flip => false removes the term with the flipped helicity, and pq_dy_zpol:asymmetries(R) gives the asymmetries in bins with errors.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    sanc_polarized.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [16].

## 8. Conclusion

All curves of both papers are reproduced: the asymmetries, the cross sections of each combination of helicities and their electroweak corrections. For this the scheme, the scale, the densities and two conventions had to be found from the numbers. A reader who uses the figures should know that A_L has the opposite sign to the printed definition and that μ⁺ and μ⁻ are exchanged. For polarized densities the subtraction of photons needs a further term, which is small here.

## References

[1] STAR Collaboration, L. Adamczyk, J. K. Adkins and others. Measurement of longitudinal spin asymmetries for weak boson production in polarized proton-proton collisions at RHIC. Phys. Rev. Lett. 113, 072301 (2014) (2014). <https://arxiv.org/abs/1404.6880>

[2] A. Arbuzov, S. Bondarenko, Y. Dydyshka and others. Electroweak Effects in Neutral Current Drell-Yan Processes within SANC System. (2022). <https://arxiv.org/abs/2212.05292>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] S. Bondarenko, Y. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. EW one-loop corrections to the longitudinally polarized Drell–Yan scattering. (I). The Neutral current case. (2022). <https://arxiv.org/abs/2211.03561>

[5] S. Bondarenko, Y. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Hadron-hadron collision mode in ReneSANCe-v1.3.0. arXiv preprint (2022). <https://arxiv.org/abs/2207.04332>

[6] R. D. Ball, V. Bertone, S. Carrazza and others. Parton distributions with LHC data. (2012). <https://arxiv.org/abs/1207.1303>

[7] E. R. Nocera, R. D. Ball, S. Forte, G. Ridolfi, J. Rojo. A first unbiased global determination of polarized PDFs and their uncertainties. (2014). <https://arxiv.org/abs/1406.5539>

[8] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[9] S. Dittmaier, M. Kramer. Electroweak radiative corrections to W-boson production at hadron colliders. Phys.Rev.D65:073007,2002 (2001). <https://arxiv.org/abs/hep-ph/0109062>

[10] B. Ananthanarayan, S. D. Rindani. Helicity-Flip Bremsstrahlung and the Measurement of CP-Violating Form Factors in Polarized e⁺e⁻ Collisions. Phys.Rev. D52 (1995) 2684-2689 (1995). <https://arxiv.org/abs/hep-ph/9505239>

[11] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[12] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[13] T. Gehrmann. QCD corrections to the longitudinally polarized Drell-Yan process. Nucl.Phys. B498 (1997) 245-266 (1997). <https://arxiv.org/abs/hep-ph/9702263>

[14] T. Gehrmann. QCD Corrections to Double and Single Spin Asymmetries in Vector Boson Production at Polarized Hadron Colliders. Nucl.Phys. B534 (1998) 21-39 (1997). <https://arxiv.org/abs/hep-ph/9710508>

[15] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[16] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

