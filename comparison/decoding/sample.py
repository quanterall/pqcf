"""Surface-code models and syndromes from Stim, decoded by PyMatching with PQCF's integer weights.

    python comparison/decoding/sample.py OUT_DIR [SHOTS]       # needs stim, pymatching, numpy; the published run: 1.16.0 and 2.4.0

For distances 3, 5, 7 (as many rounds) and p = 0.1, 0.4, 0.6, 0.8 % in all four places of Stim's rotated memory: NAME.dem, the error
model with decomposed errors, and NAME.txt, a line per shot: PyMatching's weight, its prediction, the observable, the fired detectors.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pymatching
import stim

UNIT = 1000                                                     # as pq_matching:from_dem(Text, 1000)
out, shots = Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 20000
out.mkdir(parents=True, exist_ok=True)


def edges(dem):
    """parts with the same detectors and observable combined to the probability of an odd number of them"""
    probability = {}
    for inst in dem:
        if inst.type != "error":
            continue
        p = inst.args_copy()[0]
        for part in inst.target_groups():
            dets = tuple(sorted(t.val for t in part if t.is_relative_detector_id()))
            key = dets, sum(t.is_logical_observable_id() for t in part) % 2
            q = probability.get(key, 0.0)
            if dets:
                probability[key] = q * (1 - p) + p * (1 - q)
    return {k: math.floor(UNIT * math.log((1 - p) / p) + 0.5) for k, p in probability.items()}


for d in (3, 5, 7):
    for p in (0.001, 0.004, 0.006, 0.008):
        name = f"d{d}_p{round(p * 1000):03d}"
        circuit = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d, after_clifford_depolarization=p,
                                         before_measure_flip_probability=p, after_reset_flip_probability=p,
                                         before_round_data_depolarization=p)
        dem = circuit.detector_error_model(decompose_errors=True).flattened()
        (out / f"{name}.dem").write_text(f"{dem}\n")
        det, obs = circuit.compile_detector_sampler(seed=2026).sample(shots, separate_observables=True)
        m = pymatching.Matching()
        for (dets, o), w in edges(dem).items():
            how = dict(weight=w, fault_ids={0} if o else set(), merge_strategy="smallest-weight")
            m.add_edge(*dets, **how) if len(dets) == 2 else m.add_boundary_edge(dets[0], **how)
        pred, weight = m.decode_batch(det, return_weights=True)
        with open(out / f"{name}.txt", "w") as f:
            for s, q, w, o in zip(det, pred, weight, obs):
                print(round(w), int(q[0]), int(o[0]), *np.nonzero(s)[0], file=f)
        print(name, "PyMatching failures", int((pred[:, 0] != obs[:, 0]).sum()), "of", shots)
