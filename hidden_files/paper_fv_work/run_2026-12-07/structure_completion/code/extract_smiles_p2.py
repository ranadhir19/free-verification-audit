#!/usr/bin/env python3
"""Panel-2 structure completion, step 2 (design record 2026-12-07 s.2.2).

Stream-extract canonical SMILES for the Panel-2 MISSING molecule set
(Panel-2 distinct molecules minus those already in the deposited
rebuild/data/smiles.csv) from the checksum-verified ChEMBL 36 chemreps
file. Logic mirrors rebuild/code/extract_smiles.py verbatim (same
columns, same non-empty-SMILES rule, sorted output); only the need set,
source path and output path differ.

Usage: extract_smiles_p2.py <chemreps.txt.gz>
Outputs (in ../data relative to this script's run dir):
  smiles_p2_missing.csv  (mol_id, canonical_smiles)
  panel2_molecule_sets.json (set sizes for the record)
"""
import csv
import gzip
import json
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.path.dirname(HERE)  # structure_completion/
BASE = os.path.abspath(os.path.join(SC, "..", "..", ".."))
P2DATA = os.path.join(BASE, "improvement_2026-12-05", "free_verification",
                      "second_corpus", "data")
REBUILD_DATA = os.path.join(BASE, "free_verification_work", "rebuild", "data")
SRC = sys.argv[1]

need_all = set()
for name in ("edges_pre.csv", "edges_post.csv"):
    need_all |= set(pd.read_csv(os.path.join(P2DATA, name),
                                usecols=["mol_id"]).mol_id)
deposited = set(pd.read_csv(os.path.join(REBUILD_DATA, "smiles.csv"),
                            usecols=["mol_id"]).mol_id)
missing = need_all - deposited
overlap = need_all & deposited
print(f"panel2 distinct molecules: {len(need_all)}", flush=True)
print(f"already in deposited smiles.csv: {len(overlap)}", flush=True)
print(f"missing set: {len(missing)}", flush=True)

found = {}
with gzip.open(SRC, "rt") as f:
    header = f.readline().rstrip("\n").split("\t")
    i_id = header.index("chembl_id")
    i_sm = header.index("canonical_smiles")
    for line in f:
        parts = line.rstrip("\n").split("\t")
        mid = parts[i_id]
        if mid in missing and parts[i_sm]:
            found[mid] = parts[i_sm]
print(f"missing molecules with canonical_smiles in chemreps: {len(found)}")
print(f"missing molecules NOT found / empty SMILES: {len(missing) - len(found)}")

out = os.path.join(SC, "data", "smiles_p2_missing.csv")
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["mol_id", "canonical_smiles"])
    for mid in sorted(found):
        w.writerow([mid, found[mid]])
print(f"wrote {out}")

sets = {"panel2_distinct_molecules": int(len(need_all)),
        "already_in_deposited_smiles": int(len(overlap)),
        "missing_set": int(len(missing)),
        "extracted_with_smiles": int(len(found)),
        "not_found_or_empty": int(len(missing) - len(found)),
        "overlap_ids_sorted": sorted(overlap)}
with open(os.path.join(SC, "data", "panel2_molecule_sets.json"), "w") as f:
    json.dump(sets, f, indent=2)
print("wrote panel2_molecule_sets.json")
