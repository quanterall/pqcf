# Test of the quoted errors

The errors of the comparisons with random shifts come from the scatter of 8 shifts. To test them, each script was run again with the same number of
points and other starts of the random numbers, once to twelve times. Each difference from the stored number is divided by the two errors in quadrature.
The root of the mean square (rms) of these pulls is about 1.2 if the errors are right and the numbers independent. With few numbers, or numbers that
share their points, it varies much more.

| script or part | paper | repeats | numbers | rms of each repeat | above 3 errors | above 5 errors |
| --- | --- | --- | --- | --- | --- | --- |
| prompt | [2506.09700](https://arxiv.org/abs/2506.09700) | 12 | 15 | 1.35, 2.19, 1.38, 1.73, 1.39, 2.65, 0.97, 1.48, 1.16, 1.08, 1.28, 0.97 | 0, 5, 2, 2, 0, 5, 0, 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0 |
| sabs | [2312.14766](https://arxiv.org/abs/2312.14766) | 2 | 16 | 0.25, 0.58 | 0, 0 | 0, 0 |
| qcd | [hep-ph/0610268](https://arxiv.org/abs/hep-ph/0610268) | 2 | 1 | 0.68, 0.02 | 0, 0 | 0, 0 |
| ffbb | [hep-ph/0506120](https://arxiv.org/abs/hep-ph/0506120) | 2 | 10 | 0.74, 0.65 | 0, 0 | 0, 0 |
| sanc_pairs | [1706.05571](https://arxiv.org/abs/1706.05571) | 2 | 6 | 1.53, 1.70 | 0, 0 | 0, 0 |
| mue | [2112.09361](https://arxiv.org/abs/2112.09361) | 2 | 10 | 0.18, 0.55 | 0, 0 | 0, 0 |
| top_lnu | [hep-ph/0703043](https://arxiv.org/abs/hep-ph/0703043) | 2 | 1 | 0.58, 0.37 | 0, 0 | 0, 0 |
| renesance_zh | [2001.10755](https://arxiv.org/abs/2001.10755) | 2 | 36 | 0.69, 0.24 | 0, 0 | 0, 0 |
| dy_cc | [hep-ph/0506110](https://arxiv.org/abs/hep-ph/0506110) | 2 | 5 | 0.74, 1.44 | 0, 0 | 0, 0 |
| nu_dis | [hep-ph/0407203](https://arxiv.org/abs/hep-ph/0407203) | 2 | 4 | 0.16, 0.54 | 0, 0 | 0, 0 |
| dy_nc | [0711.0625](https://arxiv.org/abs/0711.0625) | 2 | 11 | 0.73, 0.90 | 0, 0 | 0, 0 |
| z_gamma | [0710.3083](https://arxiv.org/abs/0710.3083) | 2 | 44 | 0.80, 0.72 | 0, 0 | 0, 0 |
| top_weak | [0903.1533](https://arxiv.org/abs/0903.1533) | 2 | 11 | 0.75, 0.97 | 0, 0 | 0, 0 |
| renesance_bhabha | [2001.10755](https://arxiv.org/abs/2001.10755) | 2 | 24 | 0.57, 0.17 | 0, 0 | 0, 0 |
| single_top | [1008.1859](https://arxiv.org/abs/1008.1859) | 2 | 63 | 0.54, 0.61 | 0, 0 | 0, 0 |
| photos | [1212.6783](https://arxiv.org/abs/1212.6783) | 2 | 596 | 1.03, 0.87 | 3, 2 | 0, 0 |
| top_gluon | [1110.3622](https://arxiv.org/abs/1110.3622) | 2 | 108 | 0.75, 0.41 | 0, 0 | 0, 0 |
| winhac | [0806.3822](https://arxiv.org/abs/0806.3822) | 1 | 274 | 0.88 | 0 | 0 |
| sanc_polarized | [2212.05292](https://arxiv.org/abs/2212.05292) | 3 | 96 | 1.22, 0.97, 1.07 | 3, 0, 1 | 1, 0, 0 |
| winhac_lhc | [1310.5994](https://arxiv.org/abs/1310.5994) | 1 | 18 | 1.32 | 0 | 0 |
| gamma_quark | [1011.5444](https://arxiv.org/abs/1011.5444) | 2 | 411 | 1.23, 1.21 | 3, 2 | 0, 0 |
| mcsanc_weak | [1207.4400](https://arxiv.org/abs/1207.4400) | 1 | 5 | 1.55 | 0 | 0 |
| mcsanc_top_qcd | [1207.4400](https://arxiv.org/abs/1207.4400) | 1 | 56 | 1.05 | 0 | 0 |
| mcsanc_top_weak | [1207.4400](https://arxiv.org/abs/1207.4400) | 1 | 34 | 0.66 | 0 | 0 |
| sanc_lhc | [1310.3644](https://arxiv.org/abs/1310.3644) | 3 | 664 | 1.14, 1.11, 1.43 | 5, 9, 12 | 2, 2, 2 |
| sanc_modules | [0812.4207](https://arxiv.org/abs/0812.4207) | 1 | 136 | 0.77 | 0 | 0 |
| winhac_talk | [0911.0572](https://arxiv.org/abs/0911.0572) | 2 | 23 | 1.31, 1.45 | 2, 0 | 0, 0 |
| mcsanc_figures | [1301.3687](https://arxiv.org/abs/1301.3687) | 1 | 281 | 1.20 | 3 | 0 |
| dy_qcd | [0901.2785](https://arxiv.org/abs/0901.2785) | 1 | 135 | 0.98 | 1 | 0 |
| renesance_pp | [2207.04332](https://arxiv.org/abs/2207.04332) | 1 | 1317 | 1.13 | 14 | 0 |

What it means for the reports:

- **arXiv:2207.04332**: averages over parts of a curve that differed from the paper by about four errors do not differ in the repeat. They were statistical.
- **arXiv:1310.3644**: the numbers above 5 errors are the means of the differences from ZGRAD2 for Z production, weighted with the errors of the bins.
  These differences change from bin to bin, so the mean depends on the weights. It is no measure of this program. The means for HORACE and SANC are stable.
- **arXiv:2506.09700**: thirteen runs at 500 GeV scatter by 0.014 to 0.016 per cent. The errors are right on average, but those of the stored run are too small
  by factors of 1.6 to 2.4.
- **All others**: no statement in the reports depends on a number that moved. Two unexplained differences, in arXiv:1207.4400 (at 87 GeV)
  and arXiv:2212.05292 (0.25 points in the correction of the asymmetry) are the same in the repeats.

Three scripts have the start as an argument, for example

    escript comparison/sanc/prompt.escript 1 1001 > new.md
    python3 comparison/sanc/tools/errors.py comparison/sanc/results/prompt.md new.md -v

`sanc_lhc.escript` and `renesance_pp.escript` have it as the last argument. For the others the option `seed` of the modules was changed in a copy of the
library. Use 1001, 2001 and so on: neighbouring seeds share starts. Scripts without random shifts are not in the table.
