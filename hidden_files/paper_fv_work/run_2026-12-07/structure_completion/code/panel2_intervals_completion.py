#!/usr/bin/env python3
"""Panel-2 structure completion — stage 2 (intervals / bootstrap /
ceilings / join checks), panel2_intervals.py logic verbatim restricted
to the STRUCTURE family on the completed basis. Relational arms are not
re-run; their 2026-12-05 ceilings are carried into the join-check file
verbatim from the prior join_checks_p2.json, labelled as such.

Outputs: table8_p2_structure.json, bootstrap_p2_structure.json,
join_checks_p2_completed.json (in ../results).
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
REBUILD = os.path.join(BASE, "free_verification_work", "rebuild")
P2 = os.path.join(BASE, "improvement_2026-12-05", "free_verification",
                  "second_corpus")
sys.path.insert(0, os.path.join(REBUILD, "code"))
from metrics import (cluster_bootstrap_bits, hanley_mcneil_se,  # noqa: E402
                     wilson)

DATA2 = os.path.join(SC, "data")
R = os.path.join(SC, "results")
cs = json.load(open(os.path.join(R, "corpus_stats2_completed.json")))
t5 = json.load(open(os.path.join(R, "table5_p2.json")))
t6 = json.load(open(os.path.join(R, "table6_p2.json")))
t7 = json.load(open(os.path.join(R, "table7_p2.json")))
pre = pd.read_csv(os.path.join(P2, "data", "edges_pre.csv"))
post = pd.read_csv(os.path.join(P2, "data", "edges_post.csv"))
desc = pd.read_csv(os.path.join(DATA2, "descriptors_p2.csv"))


def bits_ci(m):
    rlo, rhi = wilson(m["tot_wrong"] - m["ret_wrong"], m["tot_wrong"])
    slo, shi = wilson(m["ret_true"], m["tot_true"])
    lo = math.log2(slo / (1 - rlo)) if rlo < 1 and slo > 0 else float("nan")
    hi = math.log2(shi / (1 - rhi)) if rhi < 1 and shi > 0 else float("nan")
    return {"bits_lo": lo, "bits_hi": hi,
            "rho_ci": [rlo, rhi], "sigma_ci": [slo, shi]}


p = cs["p_error"]
plo, phi = wilson(cs["post_wrong"], cs["post_edges"])
t8 = {"p": {"value": p, "ci": [plo, phi], "n": cs["post_edges"]}}
for key, row in (("rule_ro5", "lipinski_ro5"), ("rule_mw", "mw_le500"),
                 ("rule_qed", "qed_ge05"), ("rule_veber", "veber"),
                 ("rule_leadlike", "leadlike")):
    m = t6[row]
    t8[key] = {**{k: m[k] for k in ("rho", "sigma", "bits")}, **bits_ci(m)}
m = t5["oracle"]
t8["oracle"] = {**{k: m[k] for k in ("rho", "sigma", "bits", "auc")},
                **bits_ci(m)}
for key, arm in (("holdout_struct", "structure_only"),
                 ("holdout_struct_tgt", "structure_target")):
    h = t7[arm]["honest"]
    t8[key] = {**{k: h[k] for k in ("rho", "sigma", "bits")}, **bits_ci(h),
               "auc_test": t7[arm]["auc_test"]}
with open(os.path.join(R, "table8_p2_structure.json"), "w") as f:
    json.dump(t8, f, indent=2)

# ---- cluster bootstrap (intervals.py masks verbatim, structure only) ----
sp = post.merge(desc, on="mol_id", how="inner").reset_index(drop=True)
ys = sp.label.values
masks_s = {
    "rule_ro5": sp.LipinskiViolations.values == 0,
    "rule_mw": sp.MolWt.values <= 500,
    "rule_qed": sp.QED.values >= 0.5,
    "rule_veber": (sp.NumRotatableBonds.values <= 10) & (sp.TPSA.values <= 140),
    "rule_leadlike": (sp.MolWt.values <= 350) & (sp.MolLogP.values <= 3),
}
orc = pd.read_csv(os.path.join(DATA2, "scores_oracle_p2.csv.gz"))
sp = sp.merge(orc, on=["target_id", "mol_id"], how="left")
oc = t5["oracle"]
masks_s["oracle"] = (sp.score.values >= oc["cut"]) if oc["direction"] == ">=" \
    else (sp.score.values <= oc["cut"])
for key, arm, tag in (("holdout_struct", "structure_only", "struct"),
                      ("holdout_struct_tgt", "structure_target", "struct_tgt")):
    sc = pd.read_csv(os.path.join(DATA2, f"scores_holdout_p2_{tag}.csv.gz"))
    scp = sc[sc.era == "post"].merge(
        sp[["target_id", "mol_id"]].assign(_i=np.arange(len(sp))),
        on=["target_id", "mol_id"], how="inner").sort_values("_i")
    h = t7[arm]["honest"]
    masks_s[key] = (scp.score.values >= h["train_cut"]) \
        if h["direction"] == ">=" else (scp.score.values <= h["train_cut"])
boot = {}
for key, keep in masks_s.items():
    boot[key] = {
        "by_molecule": cluster_bootstrap_bits(ys, keep, sp.mol_id.values),
        "by_target": cluster_bootstrap_bits(ys, keep, sp.target_id.values)}
with open(os.path.join(R, "bootstrap_p2_structure.json"), "w") as f:
    json.dump(boot, f, indent=2)


def _fmt(b):
    if b["lo"] is None:
        return f"[degenerate, valid {b['valid']}]"
    return f"[{b['lo']:+.3f}, {b['hi']:+.3f}] (valid {b['valid']})"


print(f"p2 = {p:.4f} [{plo:.3f}, {phi:.3f}]")
for k, v in boot.items():
    print(f"boot {k:18s} mol {_fmt(v['by_molecule'])} tgt {_fmt(v['by_target'])}")

# ---- rescue ceilings + join-rule checks (freeze s.4 / design record s.3) ----
def odds(x):
    return x / (1.0 - x)


def inv_odds(o):
    return o / (1.0 + o)


basis5 = t5["basis"]
p_struct = basis5["struct_post_wrong"] / (
    basis5["struct_post_true"] + basis5["struct_post_wrong"])
ceilings = {}


def ceiling(name, bits, p_prime_json, p_basis):
    if bits != bits:  # NaN: vacuous or empty filter on this panel
        ceilings[name] = {"bits": None, "p_prime": p_prime_json,
                          "identity_check": "vacuous (bits undefined)"}
        print(f"  {name:<42} bits=undefined (vacuous/empty filter) "
              f"p'={p_prime_json:.4f}")
        return
    p_calc = inv_odds(odds(p_basis) * 2 ** (-bits))
    ok = abs(p_calc - p_prime_json) < 1e-9
    ceilings[name] = {"bits": bits, "p_prime": p_prime_json,
                      "identity_check": bool(ok)}
    print(f"  {name:<42} bits={bits:+.4f} p'={p_prime_json:.4f} "
          f"identity {'PASS' if ok else 'FAIL'}")
    assert ok, name


print("\nPanel-2 structure rescue ceilings (completed basis):")
ceiling("structure oracle", t5["oracle"]["bits"], t5["oracle"]["p_prime"],
        p_struct)
ceiling("holdout struct honest", t7["structure_only"]["honest"]["bits"],
        t7["structure_only"]["honest"]["p_prime"], p_struct)
ceiling("holdout struct+tgt honest", t7["structure_target"]["honest"]["bits"],
        t7["structure_target"]["honest"]["p_prime"], p_struct)
ceiling("holdout struct oracle", t7["structure_only"]["oracle"]["bits"],
        t7["structure_only"]["oracle"]["p_prime"], p_struct)
ceiling("holdout struct+tgt oracle", t7["structure_target"]["oracle"]["bits"],
        t7["structure_target"]["oracle"]["p_prime"], p_struct)
for key in ("lipinski_ro5", "mw_le500", "qed_ge05", "veber", "leadlike"):
    ceiling(f"rule {key}", t6[key]["bits"], t6[key]["p_prime"], p_struct)
# descriptor sweeps with defined bits also carry ceilings on this basis
for name, row in t5["descriptors"].items():
    if row.get("bits") is not None:
        ceiling(f"descriptor {name}", row["bits"], row["p_prime"], p_struct)

bar2_bits = math.log2(odds(p) / odds(0.0882))
best_honest = t7["structure_target"]["honest"]
prior_join = json.load(open(os.path.join(P2, "results", "join_checks_p2.json")))
relational_ceilings = {k: v for k, v in prior_join["ceilings"].items()
                       if "relational" in k or k.startswith("tractability")}
join = {
    "basis": "completed structure basis (descriptors_p2.csv); relational "
             "ceilings carried verbatim from 2026-12-05 join_checks_p2.json",
    "nondegenerate": bool(0.0 < p < 1.0),
    "p2": p, "p2_struct_basis": p_struct,
    "bar2_at_illustrative_point_bits": bar2_bits,
    "best_honest_bits": best_honest["bits"],
    "best_honest_p_prime": best_honest["p_prime"],
    "join_i_best_honest_p_prime_lt_p2": bool(best_honest["p_prime"] < p),
    "structure_arms_all_p_prime_above_0.0882": bool(
        all(v["p_prime"] > 0.0882 for v in ceilings.values()
            if v["bits"] is not None and v["bits"] > 0)),
    "structure_any_arm_clears_bar2": bool(any(
        v["bits"] is not None and v["bits"] >= bar2_bits
        for v in ceilings.values())),
    "all_arms_incl_relational_p_prime_above_0.0882": bool(
        all(v["p_prime"] > 0.0882
            for v in list(ceilings.values()) + list(relational_ceilings.values())
            if v["bits"] is not None and v["bits"] > 0)),
    "ceilings_structure": ceilings,
    "ceilings_relational_carried_2026-12-05": relational_ceilings,
    "structure_resolution_rate_post": basis5["resolution_rate"],
    "structure_resolution_rate_pre": cs["pre_resolution_rate"],
}
with open(os.path.join(R, "join_checks_p2_completed.json"), "w") as f:
    json.dump(join, f, indent=2)
print(json.dumps({k: v for k, v in join.items()
                  if not k.startswith("ceilings")}, indent=2))
print("PANEL2 STRUCTURE COMPLETION — STAGE 2 DONE")
