#!/usr/bin/env python3
"""Cure D1: Boopathy-form analogue accounting on FV's deposited corpus.

Implements D1_DESIGN_NOTE.md exactly:
  V(C) = -log2(retained fraction)              (per-constraint volume bits)
  I_disc = -log2(#fit&generalise / #fit)       (task-level, Def 3.1 form)
FV price b(C) = log2(sigma/(1-rho)) recomputed from raw deposited files
and checked against the deposited result JSONs before any new number
is used. $0, local, deposited artefacts only.
"""
import json, math, os, sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

RUN = os.path.dirname(os.path.abspath(__file__))
REBUILD = ("/home/hatch/workspace/goals/10-journal-papers-submitted-to-good-"
           "journals/hidden_files/free_verification_work/rebuild")
P2 = ("/home/hatch/workspace/goals/10-journal-papers-submitted-to-good-"
      "journals/hidden_files/paper_fv_work/run_2026-12-07/"
      "structure_completion/results")
LOG = []

def log(msg):
    print(msg); LOG.append(msg)

def fm(labels, keep):
    labels = np.asarray(labels); keep = np.asarray(keep, dtype=bool)
    tt = int((labels == 1).sum()); tw = int((labels == 0).sum())
    rt = int((labels[keep] == 1).sum()); rw = int((labels[keep] == 0).sum())
    rho = 1 - rw / tw; sigma = rt / tt
    bits = math.log2(sigma / (1 - rho)) if sigma > 0 and rho < 1 else float("-inf")
    return dict(rho=rho, sigma=sigma, bits=bits, ret_true=rt, ret_wrong=rw,
                ret_total=rt + rw, tot_true=tt, tot_wrong=tw,
                p_prime=(rw / (rt + rw) if rt + rw else float("nan")),
                volume_bits=(-math.log2((rt + rw) / (tt + tw))
                             if rt + rw else float("inf")))

# ---------------------------------------------------------------- toy checks
log("== TOY SANITY CHECKS ==")
rng = np.random.default_rng(7)
lab = rng.integers(0, 2, 200000)
keep_rand = rng.random(200000) < 0.30
m = fm(lab, keep_rand)
log(f"toy1 truth-blind random filter (retain 30%): V={m['volume_bits']:.3f} "
    f"(expect -log2(0.30)=1.737), FV bits={m['bits']:+.4f} (expect ~0)")
assert abs(m["volume_bits"] - (-math.log2(0.30))) < 0.01
assert abs(m["bits"]) < 0.02
# label permutation leaves V unchanged, changes FV bits in general
perm = rng.permutation(lab)
mp = fm(perm, keep_rand)
assert abs(mp["volume_bits"] - m["volume_bits"]) < 1e-12
log("toy2 label permutation: V unchanged exactly (volume is label-blind) OK")
# discrete I: 1 of 8 fitting generalises -> exactly 3 bits; all -> 0
def i_disc(fit, gen):
    f = [i for i in range(len(fit)) if fit[i]]
    if not f: return None
    g = sum(1 for i in f if gen[i])
    return -math.log2(g / len(f)) if g else float("inf")
assert i_disc([1]*8, [1]+[0]*7) == 3.0
assert i_disc([1]*8, [1]*8) == 0.0
log("toy3 I_disc: 1/8 -> 3.000 bits exactly; 8/8 -> 0.000 bits exactly OK")

# ---------------------------------------------------------------- load Panel 1
desc = pd.read_csv(os.path.join(REBUILD, "data", "descriptors.csv"))
pre = pd.read_csv(os.path.join(REBUILD, "data", "edges_pre.csv"))
post = pd.read_csv(os.path.join(REBUILD, "data", "edges_post.csv"))
sp = post.merge(desc, on="mol_id", how="inner").reset_index(drop=True)
spr = pre.merge(desc, on="mol_id", how="inner").reset_index(drop=True)
log(f"\nPanel 1: post={len(post)} struct-post={len(sp)} struct-pre={len(spr)}")
t5 = json.load(open(os.path.join(REBUILD, "results", "table5.json")))
t6 = json.load(open(os.path.join(REBUILD, "results", "table6.json")))
t4 = json.load(open(os.path.join(REBUILD, "results", "table4.json")))
t7 = json.load(open(os.path.join(REBUILD, "results", "table7.json")))

# ------------------------------------------------- reproduction check (gate)
log("\n== REPRODUCTION OF DEPOSITED FV NUMBERS (gate) ==")
worst = 0.0
def check(name, mine, dep, tol=5e-4):
    global worst
    d = abs(mine - dep); worst = max(worst, d)
    status = "OK" if d <= tol else "FAIL"
    log(f"  {name:28s} recomputed={mine:+.4f} deposited={dep:+.4f} {status}")
    return d <= tol
ok = True
for name, d in t5["descriptors"].items():
    keep = (sp[name] >= d["cut"]) if d["direction"] == ">=" else (sp[name] <= d["cut"])
    ok &= check(f"desc {name}", fm(sp.label.values, keep.values)["bits"], d["bits"])
rules_post = {
    "lipinski_ro5": sp.LipinskiViolations.values == 0,
    "mw_le500": sp.MolWt.values <= 500,
    "qed_ge05": sp.QED.values >= 0.5,
    "veber": (sp.NumRotatableBonds.values <= 10) & (sp.TPSA.values <= 140),
    "leadlike": (sp.MolWt.values <= 350) & (sp.MolLogP.values <= 3)}
for name, keep in rules_post.items():
    ok &= check(f"rule {name}", fm(sp.label.values, keep)["bits"], t6[name]["bits"])
log(f"reproduction gate: {'PASS' if ok else 'FAIL'} (worst |diff|={worst:.2e})")
if not ok:
    log("STOP: reproduction failed; no new numbers trusted.")
    sys.exit(1)

# --------------------------------------- per-constraint volume bits, Panel 1
rows = []
def add(panel, family, name, metrics, basis_n):
    vb = metrics.get("volume_bits", -math.log2(metrics["ret_total"] / basis_n))
    rows.append(dict(panel=panel, family=family, constraint=name,
                     rho=metrics["rho"], sigma=metrics["sigma"],
                     fv_bits=(metrics["bits"] if math.isfinite(metrics["bits"]) else None),
                     p_prime=metrics["p_prime"], ret_total=metrics["ret_total"],
                     basis_n=basis_n, volume_bits=vb))
for name, d in t4["rows"].items():
    mm = dict(d); mm["volume_bits"] = -math.log2(d["ret_total"] / d["tot_true"] + 0) if False else -math.log2(d["ret_total"] / (d["tot_true"] + d["tot_wrong"]))
    add(1, "relational", name, mm, 23710)
for name, d in t5["descriptors"].items():
    keep = (sp[name] >= d["cut"]) if d["direction"] == ">=" else (sp[name] <= d["cut"])
    add(1, "descriptor (best cut)", name, fm(sp.label.values, keep.values), len(sp))
orc = pd.read_csv(os.path.join(REBUILD, "data", "scores_oracle.csv.gz"))
sp2 = sp.merge(orc, on=["target_id", "mol_id"], how="inner")
od = t5["oracle"]
keep = sp2.score >= od["cut"]
add(1, "descriptor oracle", "all descriptors (oracle, in-sample)",
    fm(sp2.label.values, keep.values), len(sp2))
for name, keep in rules_post.items():
    add(1, "canonical rule", name, fm(sp.label.values, keep), len(sp))
for arm, tag in [("structure_only", "holdout structure only (honest)"),
                 ("structure_target", "holdout structure + target (honest)")]:
    add(1, "holdout", tag, t7[arm]["honest"], len(sp))

# --------------------------------------- task-level I_disc, Panel 1 (19 arms)
# arms: 12 descriptor fixed cuts + 5 canonical rules (applied to PRE edges
# with the same fixed rule) + 2 holdout honest arms (train bits deposited).
arms = []
for name, d in t5["descriptors"].items():
    keep_pre = (spr[name] >= d["cut"]) if d["direction"] == ">=" else (spr[name] <= d["cut"])
    mpre = fm(spr.label.values, keep_pre.values)
    keep_post = (sp[name] >= d["cut"]) if d["direction"] == ">=" else (sp[name] <= d["cut"])
    mpost = fm(sp.label.values, keep_post.values)
    arms.append(dict(arm=f"desc {name}", bits_pre=mpre["bits"], bits_post=mpost["bits"],
                     p_prime_post=mpost["p_prime"]))
rules_pre = {
    "lipinski_ro5": spr.LipinskiViolations.values == 0,
    "mw_le500": spr.MolWt.values <= 500,
    "qed_ge05": spr.QED.values >= 0.5,
    "veber": (spr.NumRotatableBonds.values <= 10) & (spr.TPSA.values <= 140),
    "leadlike": (spr.MolWt.values <= 350) & (spr.MolLogP.values <= 3)}
for name, keep_pre in rules_pre.items():
    mpre = fm(spr.label.values, keep_pre)
    mpost = fm(sp.label.values, rules_post[name])
    arms.append(dict(arm=f"rule {name}", bits_pre=mpre["bits"], bits_post=mpost["bits"],
                     p_prime_post=mpost["p_prime"]))
for arm, tag in [("structure_only", "holdout structure only"),
                 ("structure_target", "holdout structure + target")]:
    arms.append(dict(arm=tag, bits_pre=t7[arm]["honest"]["train_bits"],
                     bits_post=t7[arm]["honest"]["bits"],
                     p_prime_post=t7[arm]["honest"]["p_prime"]))
fit = [a["bits_pre"] > 0 for a in arms]
log(f"\n== TASK-LEVEL I_disc (Panel 1, {len(arms)} structure arms) ==")
log(f"arms fitting training era (bits_pre>0): {sum(fit)} of {len(arms)}")
task = {}
for label, genfn in [("bits_post>0", lambda a: a["bits_post"] > 0),
                     ("p'_post<=0.20", lambda a: a["p_prime_post"] <= 0.20),
                     ("p'_post<=0.1877", lambda a: a["p_prime_post"] <= 0.1877),
                     ("p'_post<=0.15", lambda a: a["p_prime_post"] <= 0.15)]:
    gen = [genfn(a) for a in arms]
    nf = sum(fit); ng = sum(1 for i in range(len(arms)) if fit[i] and gen[i])
    val = i_disc(fit, gen)
    val = 0.0 if val == 0 else val
    task[label] = dict(n_fit=nf, n_fit_and_gen=ng, i_disc_bits=val)
    log(f"  generalise := {label:16s} fit={nf} fit&gen={ng} "
        f"I_disc={'inf' if val == float('inf') else round(val, 4)} bits")

# ---------------------------------------------------------------- Panel 2
t5p = json.load(open(os.path.join(P2, "table5_p2.json")))
t6p = json.load(open(os.path.join(P2, "table6_p2.json")))
t7p = json.load(open(os.path.join(P2, "table7_p2.json")))
# relational Panel 2 from the deposited integer counts (table4_p2.json,
# improvement_2026-12-05 second corpus; cross-checked against
# join_checks_p2_completed.json). NOTE (2026-12-08, PAA package prep):
# an earlier version of this block fed the manuscript Table 7 ROUNDED
# (rho, sigma) prints into the bits formula, which priced mol_seen at
# 1.9189 bits instead of the correct 1.9284 (the manuscript's +1.928 is
# computed from unrounded values). rho/sigma/bits are now derived from
# the deposited counts at full precision.
rel2_counts = {  # name: (ret_true, ret_wrong)
    "mol_seen": (196, 18), "potent_ge1": (140, 15),
    "tgt_hr_ge70": (7890, 2505)}
TT2, TW2 = 8093, 2829
for name, (rt, rw) in rel2_counts.items():
    rho = 1 - rw / TW2; sigma = rt / TT2
    mm = dict(rho=rho, sigma=sigma, ret_true=rt, ret_wrong=rw,
              ret_total=rt + rw, tot_true=TT2, tot_wrong=TW2,
              bits=math.log2(sigma / (1 - rho)),
              p_prime=rw / (rt + rw),
              volume_bits=-math.log2((rt + rw) / (TT2 + TW2)))
    add(2, "relational", name, mm, TT2 + TW2)
for name, d in t5p["descriptors"].items():
    add(2, "descriptor (best cut)", name, d, 10896)
add(2, "descriptor oracle", "all descriptors (oracle, in-sample)", t5p["oracle"], 10896)
for name, d in t6p.items():
    add(2, "canonical rule", name, d, 10896)
add(2, "holdout", "holdout structure only (honest)", t7p["structure_only"]["honest"], 10896)
add(2, "holdout", "holdout structure + target (honest)", t7p["structure_target"]["honest"], 10896)

# ---------------------------------------------------------------- correlations
df = pd.DataFrame(rows)
p1 = df[(df.panel == 1) & df.fv_bits.notna()]
rho_all = spearmanr(p1.volume_bits, p1.fv_bits)
sub = p1[p1.sigma >= 0.5]
rho_sub = spearmanr(sub.volume_bits, sub.fv_bits)
log(f"\n== RANK AGREEMENT (Panel 1) ==")
log(f"Spearman(volume_bits, FV bits), all {len(p1)} arms: rho={rho_all.statistic:+.3f} p={rho_all.pvalue:.2g}")
log(f"Spearman, sigma>=0.5 subset ({len(sub)} arms): rho={rho_sub.statistic:+.3f} p={rho_sub.pvalue:.2g}")
top_v = p1.sort_values("volume_bits", ascending=False).iloc[0]
top_f = p1.sort_values("fv_bits", ascending=False).iloc[0]
bot_f = p1.sort_values("fv_bits").iloc[0]
log(f"largest V: {top_v.constraint} V={top_v.volume_bits:.3f} FV={top_v.fv_bits:+.3f}")
log(f"largest FV: {top_f.constraint} FV={top_f.fv_bits:+.3f} V={top_f.volume_bits:.3f}")
log(f"smallest FV: {bot_f.constraint} FV={bot_f.fv_bits:+.3f} V={bot_f.volume_bits:.3f}")

out = dict(toy_checks="PASS (see run log)",
           reproduction_gate="PASS",
           task_level_panel1=task, arms_panel1=arms,
           spearman_panel1=dict(all=float(rho_all.statistic), all_p=float(rho_all.pvalue),
                                sigma_ge_half=float(rho_sub.statistic),
                                sigma_ge_half_p=float(rho_sub.pvalue)),
           rows=rows)
with open(os.path.join(RUN, "results.json"), "w") as f:
    json.dump(out, f, indent=2, default=str)
df.to_csv(os.path.join(RUN, "comparison_table.csv"), index=False)
with open(os.path.join(RUN, "run_log.txt"), "w") as f:
    f.write("\n".join(LOG) + "\n")
log("\nwrote results.json, comparison_table.csv, run_log.txt")
