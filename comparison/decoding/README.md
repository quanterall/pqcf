# Minimum-weight decoding against PyMatching

`pq_matching` against [PyMatching](https://github.com/oscarhiggott/PyMatching) 2.4.0 ([arXiv:2303.15933](https://arxiv.org/abs/2303.15933)) on
syndromes of Stim's ([arXiv:2103.02202](https://arxiv.org/abs/2103.02202)) rotated surface-code memory: distances 3, 5 and 7, as many
rounds, and p = 0.1 to 0.8 % for all four kinds of circuit noise. Both decoders get the same integer weights.

**Result.** The least weight is the same for all 240,000 syndromes, and PQCF proves each of its corrections minimal: the cuts
it returns are checked against the whole graph ([decision record Q6](../../docs/decisions/Q6-decoding.md)). The predicted observables differ
8 times, where two corrections of the same weight exist and the decoders pick different ones.

| model | detectors | edges | syndromes | mean fired | proved minimal | weight as PyMatching | prediction as PyMatching | failures PQCF | failures PyMatching |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| d3_p001 | 24 | 78 | 20000 | 0.3 | 20000 | 20000 | 20000 | 17 | 17 |
| d3_p004 | 24 | 78 | 20000 | 1.1 | 20000 | 20000 | 20000 | 225 | 225 |
| d3_p006 | 24 | 78 | 20000 | 1.6 | 20000 | 20000 | 20000 | 485 | 485 |
| d3_p008 | 24 | 78 | 20000 | 2.1 | 20000 | 20000 | 20000 | 811 | 811 |
| d5_p001 | 120 | 502 | 20000 | 1.7 | 20000 | 20000 | 20000 | 2 | 2 |
| d5_p004 | 120 | 502 | 20000 | 6.8 | 20000 | 20000 | 20000 | 139 | 139 |
| d5_p006 | 120 | 502 | 20000 | 9.8 | 20000 | 20000 | 19999 | 506 | 507 |
| d5_p008 | 120 | 502 | 20000 | 12.7 | 20000 | 20000 | 19998 | 1031 | 1029 |
| d7_p001 | 336 | 1558 | 20000 | 5.3 | 20000 | 20000 | 20000 | 0 | 0 |
| d7_p004 | 336 | 1558 | 20000 | 20.3 | 20000 | 20000 | 20000 | 79 | 79 |
| d7_p006 | 336 | 1558 | 20000 | 29.6 | 20000 | 20000 | 19998 | 414 | 414 |
| d7_p008 | 336 | 1558 | 20000 | 38.2 | 20000 | 20000 | 19997 | 1053 | 1050 |

"Failures" are the shots where the predicted observable is not the sampled one.

"Proved minimal" is `pq_matching:check/3`, in Erlang. The general argument is proved in Lean 4, and single syndromes are certified by its
kernel with `pq_lean:decoding/3`: `examples/lean/certificates/decoding.lean` is one with 8 fired detectors at distance 5.

## Reproduce it

```sh
git clone https://github.com/quanterall/pqcf.git && cd pqcf
rebar3 compile
escript comparison/decoding/compare.escript                    # the first 500 syndromes of two models, kept in data/
```

The whole table, with Python, `stim`, `pymatching` and `numpy` (the published run: 1.16.0 and 2.4.0; about a minute):

```sh
python comparison/decoding/sample.py /tmp/decoding             # models, syndromes, PyMatching's answers; seeded
escript comparison/decoding/compare.escript /tmp/decoding
```

Stim's samples depend on its version and the processor's vector width, so other machines may draw other syndromes; the columns "proved
minimal" and "weight as PyMatching" must equal the number of syndromes on all of them.
