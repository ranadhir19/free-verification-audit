#!/usr/bin/env python3
"""Panel-2 descriptors on the completed basis (design record s.2.4).

Combined SMILES set = deposited smiles.csv rows for the 843 overlap
molecules + data/smiles_p2_missing.csv (extracted from the verified
ChEMBL 36 chemreps). Runs the identical descriptors.py logic
(descriptor_core.py) over all 45,051 Panel-2 molecules.
Output: data/descriptors_p2.csv (deposited schema) +
results/descriptors_p2_meta.json (RDKit version, parse failures —
counted and listed, never repaired by hand).
"""
import json
import os
import sys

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

need_all = set()
for name in ("edges_pre.csv", "edges_post.csv"):
    need_all |= set(pd.read_csv(os.path.join(P2DATA, name),
                                usecols=["mol_id"]).mol_id)
dep_smiles = pd.read_csv(os.path.join(REBUILD_DATA, "smiles.csv"))
overlap = dep_smiles[dep_smiles.mol_id.isin(need_all)]
missing = pd.read_csv(os.path.join(SC, "data", "smiles_p2_missing.csv"))
combined = pd.concat([overlap, missing], ignore_index=True)
combined = combined.sort_values("mol_id").reset_index(drop=True)
assert len(combined) == len(set(combined.mol_id)), "duplicate mol_id"
print(f"combined SMILES rows: {len(combined)} "
      f"(overlap {len(overlap)} + extracted {len(missing)})")
combined.to_csv(os.path.join(SC, "data", "smiles_p2_all.csv"), index=False)

rows, fail_ids = [], []
for mid, smi in zip(combined.mol_id, combined.canonical_smiles):
    row, ok = compute_row(mid, smi)
    if ok:
        rows.append(row)
    else:
        fail_ids.append(mid)
out = pd.DataFrame(rows)
out_path = os.path.join(SC, "data", "descriptors_p2.csv")
out.to_csv(out_path, index=False)
meta = {"rdkit_version": rdkit_version,
        "smiles_rows": int(len(combined)),
        "parsed_ok": int(len(out)),
        "parse_failures": int(len(fail_ids)),
        "parse_failure_ids": fail_ids}
with open(os.path.join(SC, "results", "descriptors_p2_meta.json"), "w") as f:
    json.dump(meta, f, indent=2)
print(meta)
print(f"wrote {out_path}")
