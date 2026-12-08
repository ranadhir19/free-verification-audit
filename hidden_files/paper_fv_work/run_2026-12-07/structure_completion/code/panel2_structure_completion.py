#!/usr/bin/env python3
"""Panel-2 structure-family completion — measurement stage.

Design record 2026-12-07 s.2.5: re-run the Panel-2 STRUCTURE arms through
the identical pipeline logic used on 2026-12-05 (panel2_run.py's
structure path), changing ONLY the descriptors input: the completed
basis data/descriptors_p2.csv instead of the deposited Panel-1
descriptors.csv. Relational arms are NOT re-run. Metric definitions are
imported from rebuild/code/metrics.py and bar.py, not re-implemented —
exactly as panel2_run.py did.

Outputs mirror the 2026-12-05 naming, in ../results and ../data:
  table5_p2.json, table6_p2.json, table7_p2.json, bar2.json,
  corpus_stats2_completed.json, scores_oracle_p2.csv.gz,
  scores_holdout_p2_struct.csv.gz, scores_holdout_p2_struct_tgt.csv.gz
"""
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.path.dirname(HERE)
BASE = os.path.abspath(os.path.join(SC, "..", "..", ".."))
REBUILD = os.path.join(BASE, "free_verification_work", "rebuild")
P2 = os.path.join(BASE, "improvement_2026-12-05", "free_verification",
                  "second_corpus")
sys.path.insert(0, os.path.join(REBUILD, "code"))
from metrics import auc_rank, filter_metrics, sweep  # noqa: E402
from bar import static_bar  # noqa: E402

DATA2 = os.path.join(SC, "data")
RES2 = os.path.join(SC, "results")
os.makedirs(DATA2, exist_ok=True)
os.makedirs(RES2, exist_ok=True)
DESCRIPTORS = ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors",
               "NumRotatableBonds", "RingCount", "NumAromaticRings",
               "FractionCSP3", "HeavyAtomCount", "QED", "LipinskiViolations"]

pre = pd.read_csv(os.path.join(P2, "data", "edges_pre.csv"))
post = pd.read_csv(os.path.join(P2, "data", "edges_post.csv"))
cs_prior = json.load(open(os.path.join(P2, "results", "corpus_stats2.json")))
p2 = cs_prior["p_error"]
assert abs(float((post.label == 0).mean()) - p2) < 1e-15

# ------------------------------------------- structure (t5) + rules (t6)
# panel2_run.py structure path verbatim; only the descriptors source and
# the added pre-edge resolution accounting differ.
desc = pd.read_csv(os.path.join(SC, "data", "descriptors_p2.csv"))
sp = post.merge(desc, on="mol_id", how="inner").reset_index(drop=True)
ys = sp.label.values
print(f"structure-resolved post edges: {len(sp)} of {len(post)} "
      f"({len(sp)/len(post):.4f})")
tr_all = pre.merge(desc, on="mol_id", how="inner").reset_index(drop=True)
print(f"structure-resolved pre edges: {len(tr_all)} of {len(pre)} "
      f"({len(tr_all)/len(pre):.4f})")
t5 = {"basis": {"struct_post_edges": int(len(sp)),
                "struct_post_true": int((ys == 1).sum()),
                "struct_post_wrong": int((ys == 0).sum()),
                "post_edges_total": int(len(post)),
                "resolution_rate": float(len(sp) / len(post))},
      "descriptors": {}}
for name in DESCRIPTORS:
    v = sp[name].values.astype(float)
    sw = sweep(v, ys)
    t5["descriptors"][name] = {"auc": auc_rank(v, ys), **sw}
X = sp[DESCRIPTORS].values.astype(float)
mu, sd = X.mean(axis=0), X.std(axis=0)
sd[sd == 0] = 1.0
Xs = (X - mu) / sd
model = LogisticRegression(C=1.0, solver="lbfgs", max_iter=1000)
model.fit(Xs, ys)
score = model.predict_proba(Xs)[:, 1]
sw = sweep(score, ys)
t5["oracle"] = {"auc": auc_rank(score, ys), **sw,
                "model": "LogisticRegression(C=1.0, lbfgs, max_iter=1000) "
                         "on 12 standardized descriptors, in-sample"}
with open(os.path.join(RES2, "table5_p2.json"), "w") as f:
    json.dump(t5, f, indent=2)
sp_out = sp[["target_id", "mol_id"]].copy()
sp_out["score"] = score
with gzip.open(os.path.join(DATA2, "scores_oracle_p2.csv.gz"), "wt") as f:
    sp_out.to_csv(f, index=False)
rules = {"lipinski_ro5": (sp.LipinskiViolations.values == 0),
         "mw_le500": (sp.MolWt.values <= 500),
         "qed_ge05": (sp.QED.values >= 0.5),
         "veber": (sp.NumRotatableBonds.values <= 10) & (sp.TPSA.values <= 140),
         "leadlike": (sp.MolWt.values <= 350) & (sp.MolLogP.values <= 3)}
t6 = {k: filter_metrics(ys, keep) for k, keep in rules.items()}
with open(os.path.join(RES2, "table6_p2.json"), "w") as f:
    json.dump(t6, f, indent=2)
print(f"oracle: AUC={t5['oracle']['auc']:.4f} bits={t5['oracle']['bits']:+.3f}")
for k, v in t6.items():
    print(f"rule {k:14s} rho={v['rho']:.4f} sigma={v['sigma']:.4f} "
          f"bits={v['bits']:+.3f} p'={v['p_prime']:.4f}")

# ------------------------------------------------------------ holdout (t7)
tr = tr_all
te = sp
print(f"holdout train (struct pre): {len(tr)}; test (struct post): {len(te)}")
targets_sorted = sorted(tr.target_id.unique())


def design(df, with_target):
    Xd = df[DESCRIPTORS].values.astype(float)
    if with_target:
        oh = np.zeros((len(df), len(targets_sorted)))
        idx = df.target_id.map(
            {t: i for i, t in enumerate(targets_sorted)}).values
        oh[np.arange(len(df)), idx] = 1.0
        Xd = np.hstack([Xd, oh])
    return Xd


def run_arm(with_target, tag):
    Xtr_raw = design(tr, with_target)
    Xte_raw = design(te, with_target)
    nd = len(DESCRIPTORS)
    mu7 = Xtr_raw[:, :nd].mean(axis=0)
    sd7 = Xtr_raw[:, :nd].std(axis=0)
    sd7[sd7 == 0] = 1.0
    Xtr = Xtr_raw.copy(); Xte = Xte_raw.copy()
    Xtr[:, :nd] = (Xtr_raw[:, :nd] - mu7) / sd7
    Xte[:, :nd] = (Xte_raw[:, :nd] - mu7) / sd7
    m = LogisticRegression(C=1.0, solver="lbfgs", max_iter=1000)
    m.fit(Xtr, tr.label.values)
    s_tr = m.predict_proba(Xtr)[:, 1]
    s_te = m.predict_proba(Xte)[:, 1]
    honest = sweep(s_tr, tr.label.values)
    keep_te = (s_te >= honest["cut"]) if honest["direction"] == ">=" \
        else (s_te <= honest["cut"])
    fm_honest = filter_metrics(te.label.values, keep_te)
    oracle = sweep(s_te, te.label.values)
    res = {"auc_train": auc_rank(s_tr, tr.label.values),
           "auc_test": auc_rank(s_te, te.label.values),
           "honest": {"train_cut": honest["cut"],
                      "direction": honest["direction"],
                      "train_rho": honest["rho"],
                      "train_sigma": honest["sigma"],
                      "train_bits": honest["bits"], **fm_honest},
           "oracle": oracle,
           "n_train": int(len(tr)), "n_test": int(len(te))}
    dep = pd.concat([
        tr[["target_id", "mol_id"]].assign(era="pre", score=s_tr),
        te[["target_id", "mol_id"]].assign(era="post", score=s_te)],
        ignore_index=True)
    with gzip.open(os.path.join(DATA2, f"scores_holdout_p2_{tag}.csv.gz"),
                   "wt") as f:
        dep.to_csv(f, index=False)
    return res


out7 = {"structure_only": run_arm(False, "struct"),
        "structure_target": run_arm(True, "struct_tgt"),
        "train_basis": "structure-resolved pre edges",
        "test_basis": "structure-resolved post edges"}
with open(os.path.join(RES2, "table7_p2.json"), "w") as f:
    json.dump(out7, f, indent=2)
for arm, r in out7.items():
    if isinstance(r, dict) and "auc_train" in r:
        h, o = r["honest"], r["oracle"]
        print(f"{arm}: AUCtr={r['auc_train']:.4f} AUCte={r['auc_test']:.4f} "
              f"honest bits={h['bits']:+.3f} p'={h['p_prime']:.4f} | "
              f"oracle bits={o['bits']:+.3f}")

# ------------------------------------------------------------------- bar
bar2 = {"p": p2, "static": static_bar(p2)}
with open(os.path.join(RES2, "bar2.json"), "w") as f:
    json.dump(bar2, f, indent=2)
print(f"panel2 static bar at pc=0.0882: rho*={bar2['static']['rho_star']:.4f} "
      f"bits={bar2['static']['bits']:.4f}")

# ------------------------------------------- corpus stats, completed basis
stats = dict(cs_prior)
stats["structure_basis"] = "completed (descriptors_p2.csv, ChEMBL 36 chemreps)"
stats["struct_post_edges"] = int(len(sp))
stats["struct_pre_edges"] = int(len(tr_all))
stats["post_resolution_rate"] = float(len(sp) / len(post))
stats["pre_resolution_rate"] = float(len(tr_all) / len(pre))
stats["struct_post_potent"] = int((ys == 1).sum())
stats["struct_post_wrong"] = int((ys == 0).sum())
stats["p_error_struct_basis"] = float((ys == 0).mean())
with open(os.path.join(RES2, "corpus_stats2_completed.json"), "w") as f:
    json.dump(stats, f, indent=2)
print(json.dumps({k: stats[k] for k in (
    "post_resolution_rate", "pre_resolution_rate", "p_error_struct_basis")},
    indent=2))
print("PANEL2 STRUCTURE COMPLETION — MEASUREMENT DONE")
