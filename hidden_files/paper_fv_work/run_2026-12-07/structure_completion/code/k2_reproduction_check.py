#!/usr/bin/env python3
"""K2 instrument reproduction check (design record 2026-12-07 s.2.3).

Recompute descriptors for the 843 Panel-2 molecules already present in
the deposited rebuild/data/descriptors.csv, from their deposited SMILES,
using the identical descriptors.py logic (descriptor_core.py, copied
verbatim) in the rebuild venv (RDKit 2026.09.1). Compare all 12
descriptor values x 843 molecules against the deposited descriptors.csv.

PASS criterion (design record s.2.3: match "at the pipeline's printed
precision"): the pipeline prints at most 6 decimal places anywhere
(p-values 6 dp; tables 3-4 dp), so the check is PASS iff every
recomputed value equals the deposited value after rounding both to 6
decimal places. Exact float equality and the max abs difference are
also reported in full: last-ulp CSV round-trip noise (~1e-13) is
expected on the continuous descriptors and is not a systematic
mismatch; any difference surviving the 6-dp rounding, or any integer
descriptor mismatch, is a systematic mismatch and stops the leg per K2.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from rdkit import RDLogger, __version__ as rdkit_version

RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.path.dirname(HERE)
BASE = os.path.abspath(os.path.join(SC, "..", "..", ".."))
P2DATA = os.path.join(BASE, "improvement_2026-12-05", "free_verification",
                      "second_corpus", "data")
REBUILD_DATA = os.path.join(BASE, "free_verification_work", "rebuild", "data")
sys.path.insert(0, HERE)
from descriptor_core import compute_row  # noqa: E402

DESCRIPTORS = ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors",
               "NumRotatableBonds", "RingCount", "NumAromaticRings",
               "FractionCSP3", "HeavyAtomCount", "QED", "LipinskiViolations"]

need_all = set()
for name in ("edges_pre.csv", "edges_post.csv"):
    need_all |= set(pd.read_csv(os.path.join(P2DATA, name),
                                usecols=["mol_id"]).mol_id)
smiles = pd.read_csv(os.path.join(REBUILD_DATA, "smiles.csv"))
dep_desc = pd.read_csv(os.path.join(REBUILD_DATA, "descriptors.csv"))
overlap_ids = sorted(need_all & set(smiles.mol_id))
print(f"overlap molecules: {len(overlap_ids)}")
assert len(overlap_ids) == 843, len(overlap_ids)

smiles_map = dict(zip(smiles.mol_id, smiles.canonical_smiles))
dep = dep_desc.set_index("mol_id")

rows, fails = [], []
for mid in overlap_ids:
    row, ok = compute_row(mid, smiles_map[mid])
    if ok:
        rows.append(row)
    else:
        fails.append(mid)
print(f"recomputed: {len(rows)}; parse failures on recompute: {len(fails)}")
mine = pd.DataFrame(rows).set_index("mol_id")

per_desc = {}
n_exact = 0
n_printed = 0
n_cells = 0
max_abs = 0.0
worst = None
mismatch_mols = []
for d in DESCRIPTORS:
    a = dep.loc[overlap_ids, d].astype(float).values
    b = mine.loc[overlap_ids, d].astype(float).values
    diff = np.abs(a - b)
    eq = diff == 0.0
    printed_eq = np.round(a, 6) == np.round(b, 6)
    n_exact += int(eq.sum())
    n_printed += int(printed_eq.sum())
    n_cells += len(a)
    per_desc[d] = {"exact_matches": int(eq.sum()),
                   "matches_at_6dp_printed_precision": int(printed_eq.sum()),
                   "n": int(len(a)),
                   "max_abs_diff": float(diff.max())}
    if diff.max() > max_abs:
        max_abs = float(diff.max())
        worst = (d, overlap_ids[int(diff.argmax())])
    bad = [overlap_ids[i] for i in np.where(~printed_eq)[0]]
    mismatch_mols.extend(bad)

result = {
    "check": "K2 descriptor reproduction, 843 overlap molecules x 12 descriptors",
    "rdkit_version": rdkit_version,
    "molecules_recomputed": int(len(rows)),
    "parse_failures_on_recompute": fails,
    "cells_compared": int(n_cells),
    "cells_exactly_equal": int(n_exact),
    "cells_matching_at_6dp_printed_precision": int(n_printed),
    "max_abs_diff_overall": max_abs,
    "worst_cell": worst,
    "molecules_with_any_mismatch_at_printed_precision":
        sorted(set(mismatch_mols)),
    "per_descriptor": per_desc,
    "verdict": "PASS" if n_printed == n_cells and not fails else "FAIL",
}
out = os.path.join(SC, "logs", "k2_reproduction_check.json")
with open(out, "w") as f:
    json.dump(result, f, indent=2)
print(json.dumps({k: result[k] for k in
                  ("cells_compared", "cells_exactly_equal",
                   "cells_matching_at_6dp_printed_precision",
                   "max_abs_diff_overall", "verdict")}, indent=2))
print(f"wrote {out}")
sys.exit(0 if result["verdict"] == "PASS" else 3)
