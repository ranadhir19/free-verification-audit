#!/usr/bin/env python3
"""Panel-2 structure-completion INDEPENDENT VALIDATION.

Written fresh for this run; imports NOTHING from the pipeline (no
metrics.py / bar.py). Re-derives from raw counts and the deposited
artefacts of this run:
  * post/pre structure resolution rates (edges vs descriptors_p2.csv)
  * p2 from edges_post labels
  * the static bar B2 at the illustrative point 0.0882 (Lemma/bar formula)
  * descriptor sweeps + in-sample oracle (fresh sweep implementation on
    descriptors_p2 + deposited oracle scores)
  * the five canonical rules from descriptors_p2
  * both holdout arms: honest cut re-derived by a fresh frozen-sweep
    implementation on the deposited TRAIN scores, applied to the
    deposited TEST scores -> p' and bits from raw counts; oracle sweeps
    on test scores likewise
  * every structure rescue ceiling by the Lemma-1 identity
Exit 0 + OVERALL PASS only if every check passes.
"""
import json
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.path.dirname(HERE)
BASE = os.path.abspath(os.path.join(SC, "..", "..", ".."))
P2 = os.path.join(BASE, "improvement_2026-12-05", "free_verification",
                  "second_corpus")
DATA2 = os.path.join(SC, "data")
R = os.path.join(SC, "results")
FAIL = []
DESCRIPTORS = ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors",
               "NumRotatableBonds", "RingCount", "NumAromaticRings",
               "FractionCSP3", "HeavyAtomCount", "QED", "LipinskiViolations"]


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name} {detail}")
    if not ok:
        FAIL.append(name)


def close(a, b, tol=1e-9):
    return a is not None and b is not None and abs(a - b) <= tol


def odds(x):
    return x / (1 - x)


def inv_odds(o):
    return o / (1 + o)


def fm(labels, keep):
    """filter metrics from raw counts (fresh implementation)."""
    labels = np.asarray(labels)
    keep = np.asarray(keep, dtype=bool)
    tt = int((labels == 1).sum()); tw = int((labels == 0).sum())
    rt = int((labels[keep] == 1).sum()); rw = int((labels[keep] == 0).sum())
    rho = 1 - rw / tw if tw else float("nan")
    sig = rt / tt if tt else float("nan")
    bits = math.log2(sig / (1 - rho)) if 0 < rho < 1 and sig > 0 else float("nan")
    pp = rw / (rt + rw) if rt + rw else float("nan")
    return {"rho": rho, "sigma": sig, "bits": bits, "p_prime": pp,
            "ret_true": rt, "ret_wrong": rw, "tot_true": tt, "tot_wrong": tw}


def fresh_sweep(values, labels, min_sigma=0.50):
    """Frozen sweep, re-implemented: cuts = unique values; '>=' first,
    then '<='; feasible iff sigma >= min_sigma and retained wrong >= 1;
    first maximum of bits in scan order wins."""
    values = np.asarray(values, dtype=float)
    labels = np.asarray(labels)
    best = None
    for direction in (">=", "<="):
        for c in np.unique(values):
            keep = values >= c if direction == ">=" else values <= c
            m = fm(labels, keep)
            if m["sigma"] >= min_sigma and m["ret_wrong"] >= 1 \
                    and math.isfinite(m["bits"]):
                if best is None or m["bits"] > best["bits"]:
                    best = dict(m, cut=float(c), direction=direction)
    return best


def same_row(mine, theirs, tol=1e-9):
    for k in ("rho", "sigma", "p_prime"):
        if not close(mine[k], theirs[k], tol):
            return False
    mb, tb = mine["bits"], theirs["bits"]
    if (mb != mb) != (tb != tb):
        return False
    if mb == mb and not close(mb, tb, tol):
        return False
    return True


# ------------------------------------------------------------------ load
pre = pd.read_csv(os.path.join(P2, "data", "edges_pre.csv"))
post = pd.read_csv(os.path.join(P2, "data", "edges_post.csv"))
desc = pd.read_csv(os.path.join(DATA2, "descriptors_p2.csv"))
cs = json.load(open(os.path.join(R, "corpus_stats2_completed.json")))
t5 = json.load(open(os.path.join(R, "table5_p2.json")))
t6 = json.load(open(os.path.join(R, "table6_p2.json")))
t7 = json.load(open(os.path.join(R, "table7_p2.json")))
bar2 = json.load(open(os.path.join(R, "bar2.json")))

# ------------------------------------------------------- resolution + p2
sp = post.merge(desc, on="mol_id", how="inner").reset_index(drop=True)
tr = pre.merge(desc, on="mol_id", how="inner").reset_index(drop=True)
res_post = len(sp) / len(post)
res_pre = len(tr) / len(pre)
check("post-edge resolution rate", close(res_post, cs["post_resolution_rate"], 1e-12)
      and close(res_post, t5["basis"]["resolution_rate"], 1e-12),
      f"{len(sp)}/{len(post)} = {res_post:.6f}")
check("pre-edge resolution rate", close(res_pre, cs["pre_resolution_rate"], 1e-12),
      f"{len(tr)}/{len(pre)} = {res_pre:.6f}")
p2 = float((post.label == 0).mean())
check("p2 from raw post labels", close(p2, cs["p_error"], 1e-12)
      and close(p2, bar2["p"], 1e-12), f"p2={p2:.6f}")
check("structure-basis counts", t5["basis"]["struct_post_edges"] == len(sp)
      and t5["basis"]["struct_post_true"] == int((sp.label == 1).sum())
      and t5["basis"]["struct_post_wrong"] == int((sp.label == 0).sum()),
      f"edges={len(sp)} potent={int((sp.label==1).sum())} "
      f"wrong={int((sp.label==0).sum())}")
p_struct = float((sp.label == 0).mean())

# ------------------------------------------------------------------- bar
b_bits = math.log2(odds(p2) / odds(0.0882))
b_rho = 1 - odds(0.0882) / odds(p2)
check("static bar B2(0.0882)", close(b_bits, bar2["static"]["bits"], 1e-12)
      and close(b_rho, bar2["static"]["rho_star"], 1e-12),
      f"bits={b_bits:.4f} rho*={b_rho:.4f}")

# ------------------------------------------------- descriptor sweeps (t5)
ys = sp.label.values
bad = []
for name in DESCRIPTORS:
    mine = fresh_sweep(sp[name].values.astype(float), ys)
    theirs = t5["descriptors"][name]
    if mine is None or not same_row(mine, theirs) \
            or not close(mine["cut"], theirs["cut"], 0.0) \
            or mine["direction"] != theirs["direction"]:
        bad.append(name)
check("table5 descriptor sweeps (fresh sweep, all 12)", not bad,
      f"failures={bad}")

# ----------------------------------------------------------------- oracle
orc = pd.read_csv(os.path.join(DATA2, "scores_oracle_p2.csv.gz"))
sp_o = sp.merge(orc, on=["target_id", "mol_id"], how="left")
assert sp_o.score.notna().all()
mine_o = fresh_sweep(sp_o.score.values, ys)
check("table5 oracle sweep on deposited scores",
      mine_o is not None and same_row(mine_o, t5["oracle"])
      and close(mine_o["cut"], t5["oracle"]["cut"], 0.0)
      and mine_o["direction"] == t5["oracle"]["direction"],
      f"bits={mine_o['bits']:+.4f} p'={mine_o['p_prime']:.4f}")

# ------------------------------------------------------------------ rules
rules = {"lipinski_ro5": sp.LipinskiViolations.values == 0,
         "mw_le500": sp.MolWt.values <= 500,
         "qed_ge05": sp.QED.values >= 0.5,
         "veber": (sp.NumRotatableBonds.values <= 10) & (sp.TPSA.values <= 140),
         "leadlike": (sp.MolWt.values <= 350) & (sp.MolLogP.values <= 3)}
bad = [k for k, keep in rules.items() if not same_row(fm(ys, keep), t6[k], 1e-12)]
check("table6 canonical rules from raw descriptors", not bad,
      f"failures={bad}")

# --------------------------------------------------------------- holdouts
for arm, tag in (("structure_only", "struct"), ("structure_target", "struct_tgt")):
    scf = pd.read_csv(os.path.join(DATA2, f"scores_holdout_p2_{tag}.csv.gz"))
    trs = tr.merge(scf[scf.era == "pre"], on=["target_id", "mol_id"], how="left")
    tes = sp.merge(scf[scf.era == "post"], on=["target_id", "mol_id"], how="left")
    assert trs.score.notna().all() and tes.score.notna().all()
    sw_tr = fresh_sweep(trs.score.values, tr.label.values)
    h = t7[arm]["honest"]
    ok_cut = sw_tr is not None and close(sw_tr["cut"], h["train_cut"], 0.0) \
        and sw_tr["direction"] == h["direction"]
    keep = (tes.score.values >= h["train_cut"]) if h["direction"] == ">=" \
        else (tes.score.values <= h["train_cut"])
    mine_h = fm(tes.label.values, keep)
    ok_h = same_row(mine_h, h, 1e-12)
    check(f"table7 {arm} honest (fresh train sweep + raw test counts)",
          bool(ok_cut and ok_h),
          f"bits={mine_h['bits']:+.4f} p'={mine_h['p_prime']:.4f}")
    mine_or = fresh_sweep(tes.score.values, tes.label.values)
    o = t7[arm]["oracle"]
    check(f"table7 {arm} oracle (fresh test sweep)",
          mine_or is not None and same_row(mine_or, o)
          and close(mine_or["cut"], o["cut"], 0.0)
          and mine_or["direction"] == o["direction"],
          f"bits={mine_or['bits']:+.4f} p'={mine_or['p_prime']:.4f}")

# --------------------------------------------------------------- ceilings
jc = json.load(open(os.path.join(R, "join_checks_p2_completed.json")))
bad = []
for name, v in jc["ceilings_structure"].items():
    if v["identity_check"] is False:
        bad.append(name)
    if v["bits"] is not None:
        p_calc = inv_odds(odds(p_struct) * 2 ** (-v["bits"]))
        if not close(p_calc, v["p_prime"], 1e-9):
            bad.append(name + " (validator identity)")
check("all structure rescue-ceiling Lemma-1 identities", not bad,
      f"failures={bad}")
bh = t7["structure_target"]["honest"]
check("join (i): best honest arm p'2 < p2 (raw numbers)",
      bool(bh["p_prime"] < p2), f"p'={bh['p_prime']:.6f} vs p2={p2:.6f}")
struct_pos = {k: v for k, v in jc["ceilings_structure"].items()
              if v["bits"] is not None and v["bits"] > 0}
check("join (ii, structure arms): every positive-bits arm p' > 0.0882",
      all(v["p_prime"] > 0.0882 for v in struct_pos.values()),
      f"min p' among positive-bits structure arms = "
      f"{min(v['p_prime'] for v in struct_pos.values()):.4f}")

print()
if FAIL:
    print(f"OVERALL FAIL ({len(FAIL)}): {FAIL}")
    sys.exit(1)
print("OVERALL PASS")
