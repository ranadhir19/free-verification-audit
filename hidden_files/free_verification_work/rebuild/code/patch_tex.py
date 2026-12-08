#!/usr/bin/env python3
"""Build files/Free_Verification_rebuilt.tex from the submission copy.

Every study-dependent number is formatted here from rebuild/results/*.json
(no hand transcription). Each replacement is asserted to occur exactly
once in the source; the script aborts otherwise. Prose replacements occur
only where the re-execution's findings require them (Section 9, and the
places that quote its numbers).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REBUILD = os.path.dirname(HERE)
GOAL = os.path.dirname(os.path.dirname(os.path.dirname(REBUILD)))
SRC = os.path.join(GOAL, "files", "Free_Verification_submission.tex")
DST = os.path.join(GOAL, "files", "Free_Verification_rebuilt.tex")
R = os.path.join(REBUILD, "results")

cs = json.load(open(os.path.join(R, "corpus_stats.json")))
t4 = json.load(open(os.path.join(R, "table4.json")))
t5 = json.load(open(os.path.join(R, "table5.json")))
t6 = json.load(open(os.path.join(R, "table6.json")))
t7 = json.load(open(os.path.join(R, "table7.json")))
t8 = json.load(open(os.path.join(R, "table8.json")))
bar = json.load(open(os.path.join(R, "bar.json")))
boot = json.load(open(os.path.join(R, "bootstrap.json")))
t8t = json.load(open(os.path.join(R, "targets8.json")))


def f4(x):
    return f"{x:.4f}"


def f3(x):
    return f"{x:.3f}"


def f3s(x):
    return f"{x:+.3f}"


def f2(x):
    return f"{x:.2f}"


def cnt(n):
    return f"{n:,}".replace(",", "{,}")


tex = open(SRC).read()
LOG = []


def rep(old, new, tag):
    global tex
    n = tex.count(old)
    assert n == 1, f"[{tag}] anchor occurs {n}x (need 1): {old[:90]!r}"
    tex = tex.replace(old, new)
    LOG.append(f"phrase [{tag}]")


def block(start_anchor, end_anchor, new_text, tag):
    """Replace the text span from start_anchor through end_anchor
    (inclusive) with new_text. Anchors must be unique."""
    global tex
    assert tex.count(start_anchor) == 1, f"[{tag}] start anchor not unique"
    assert tex.count(end_anchor) == 1, f"[{tag}] end anchor not unique"
    i = tex.index(start_anchor)
    j = tex.index(end_anchor) + len(end_anchor)
    assert i < j, f"[{tag}] anchors out of order"
    tex = tex[:i] + new_text + tex[j:]
    LOG.append(f"block [{tag}]")


# ---------------------------------------------------------------- abstract
rep("a real dated corpus of 15,564 post-cutoff ChEMBL hypotheses (12,494 genuine,\n3,070 spurious; measured error rate $p = 0.1973$)",
    f"a real dated corpus of {cnt(cs['post_edges'])} post-cutoff ChEMBL hypotheses ({cnt(cs['post_potent'])} genuine,\n{cnt(cs['post_wrong'])} spurious; measured error rate $p = {f4(cs['p_error'])}$)",
    "abstract counts")
rep("(i) Relational priors supply no signal: feature AUCs are\n$0.4957$--$0.5880$, and the molecule-level guilt-by-association prior is\nindistinguishable from chance.",
    f"(i) Relational priors split: the molecule-level guilt-by-association prior is\nindistinguishable from chance (feature AUCs ${f4(t4['aucs']['mol_seen_pre'])}$--${f4(t4['aucs']['mol_potent_pre'])}$),\nand its filters are the most destructive objects in the study; a target's\npre-cutoff hit-rate, by contrast, carries real signal (AUC ${f4(t4['aucs']['tgt_hitrate_pre'])}$)\nand its tractability filter earns ${f3s(t4['rows']['tgt_hr_ge70']['bits'])}$ bits --- still less than half the bar.",
    "abstract (i)")
rep("(ii) All five canonical medicinal-chemistry\ndrug-likeness rules are harmful: negative bits, with edge-level 95\\%\nintervals excluding zero for all five.",
    "(ii) All five canonical medicinal-chemistry\ndrug-likeness rules are harmful: negative bits, with edge-level 95\\%\nintervals excluding zero for four of the five (the fifth, Veber's rule,\nbeing indistinguishable from zero).",
    "abstract (ii)")
rep("supplies at most $+0.856$ bits under\noracle-optimistic conditions, $0.276$ bits in a leakage-free temporal\nholdout, against a requirement of $1.27$ bits under the loop model of\nSection 3 ($1.35$ bits, static threshold).",
    f"supplies at most ${f3s(t5['oracle']['bits'])}$ bits under\noracle-optimistic conditions, and ${f3(t7['structure_target']['honest']['bits'])}$ bits in a leakage-free temporal\nholdout once target identity is added to structure, against a requirement\nof ${f2(bar['headline']['bits'])}$ bits under the loop model of Section 3\n(${f2(bar['static']['bits'])}$ bits, static threshold).",
    "abstract (iii)")

# ---------------------------------------------------------------- Section 1
rep("On 15,564 dated ChEMBL hypotheses the requirement is\n$1.27$--$1.35$ bits; relational priors supply $\\leq 0$; all five canonical\ndrug-likeness rules are harmful; structure supplies at most $+0.856$ bits\neven under oracle conditions, and $0.276$ bits in a leakage-free temporal\nholdout.",
    f"On {cnt(cs['post_edges'])} dated ChEMBL hypotheses the requirement is\n${f2(bar['headline']['bits'])}$--${f2(bar['static']['bits'])}$ bits; molecule-level relational priors supply $\\leq 0$\nand target tractability ${f3s(t4['rows']['tgt_hr_ge70']['bits'])}$; all five canonical drug-likeness\nrules are harmful; structure supplies at most ${f3s(t5['oracle']['bits'])}$ bits even under\noracle conditions, and ${f3(t7['structure_target']['honest']['bits'])}$ bits in a leakage-free temporal\nholdout when target identity is added.",
    "s1 contribution 2")

# ---------------------------------------------------------------- Section 3.2
rep("p_c(r) \\;=\\; 0.0882 \\;+\\; 0.038\\,(1 - r), \\qquad r \\in [0.885, 1].",
    "p_c(r) \\;=\\; 0.0882 \\;+\\; 0.038\\,(1 - r), \\qquad r \\in [0.800, 1].",
    "eq schedule domain")
rep("the ChEMBL bar of Section 9\n($\\rho^\\star = 0.5845$ at $r = 0.885$, where it gives $p_c' = 0.0926$).",
    f"the ChEMBL bar of Section 9\n($\\rho^\\star = {f4(bar['headline']['rho_star'])}$ at $r = {f3(bar['headline']['r'])}$, where it gives $p_c' = {f4(bar['headline']['pc_prime'])}$).",
    "s3.2 chembl bar")
import math as _m
_pc_floor = 0.0882 + 0.038 * (1 - 0.800)
_implied = 1 - (_pc_floor / (1 - _pc_floor)) / (cs["p_error"] / (1 - cs["p_error"]))
_dpc = abs(_pc_floor - bar["headline"]["pc_prime"])
rep("itself: at $r = 0.885$ the schedule implies $\\rho^\\star = 0.5849$, agreeing\nwith the printed $0.5845$ to within the rounding of the printed inputs\n(the two domain floors differ by $0.0002$ in $p_c$).",
    f"itself: at $r = 0.800$ the schedule implies $\\rho^\\star = {f4(_implied)}$, agreeing\nwith the printed ${f4(bar['headline']['rho_star'])}$ to within the rounding of the printed inputs\n(the two domain floors differ by ${ _dpc:.5f}$ in $p_c$).",
    "s3.2 floor agreement")

# ---------------------------------------------------------------- Sections 4-5
rep("stream while retaining 0.62\\% of its truths",
    f"stream while retaining {f2(t4['rows']['potent_ge1']['sigma']*100)}\\% of its truths",
    "s4 aside")
rep("instance: $\\rho = 0.9902$ raises $p$ from $0.1973$ to $0.2778$.",
    f"instance: $\\rho = {f4(t4['rows']['potent_ge1']['rho'])}$ raises $p$ from ${f4(cs['p_error'])}$ to ${f4(t4['rows']['potent_ge1']['p_prime'])}$.",
    "s5 instance")

# ---------------------------------------------------------------- Section 9 intro
block("% AUTHOR INPUT NEEDED (tester defect 6): the cutoff date, the potency",
      "and in the repair log.",
      "% Design facts (cutoff, threshold, target identities) are stated in\n% the Reproducibility section; the study was executed to a design fixed\n% before execution (see the deposited pre-registration).",
      "s9 author comment")
rep("clears the threshold and wrong otherwise.",
    "clears the threshold and wrong otherwise. The execution is specified\nin full in the Reproducibility section: ChEMBL release 36, a\ndocument-year cutoff of 2018, a potency threshold of pChEMBL\n$\\geq 6.0$, and the eight highest-volume human single-protein targets\nunder a selection rule fixed before execution; the edge-level dataset\nis deposited with the code.",
    "s9 provenance sentence")

# ---------------------------------------------------------------- the bar paragraph
_st = bar["static"]
_odds_ratio = (0.0882 / (1 - 0.0882)) / (cs["p_error"] / (1 - cs["p_error"]))
block("\\textbf{The bar.} With 15,564 hypotheses, 12,494 genuine and 3,070",
      "which accounting is used.",
      f"\\textbf{{The bar.}} With {cnt(cs['post_edges'])} hypotheses, {cnt(cs['post_potent'])} genuine and {cnt(cs['post_wrong'])}\nspurious, the measured hypothesis-error rate is $p = {f4(cs['p_error'])}$ against\n$p_c = 0.0882$: the corpus, run through the loop at its pre-registered\noperating point \\cite{{ghosh-throughput}}, is collapsed. The requirement on a\nsound constraint comes in the two accountings of Section 8. Against a static\nthreshold, Lemma 1 alone requires $(1-\\rho^\\star) \\leq\n\\mathrm{{odds}}(p_c)/\\mathrm{{odds}}(p) = {f4(_odds_ratio)}$, i.e.\\ $\\rho^\\star = {f4(_st['rho_star'])}$,\nor ${f3(_st['bits'])}$ bits. Under the loop model the threshold rises as the stream\nshrinks: at the rescue point the retained fraction is $r = {f3(bar['headline']['r'])}$ and the\nschedule (\\ref{{eq:schedule}}) gives $p_c' = {f4(bar['headline']['pc_prime'])}$, relaxing the requirement\nto $\\rho^\\star = {f4(bar['headline']['rho_star'])}$, i.e.\\ ${f3(bar['headline']['bits'])}$ bits. We quote the bar as\n${f2(bar['headline']['bits'])}$--${f2(_st['bits'])}$ bits; Section 9.5 shows the full sensitivity range over\nplausible schedules is ${f2(bar['kappa_sweep']['0.057']['bits'])}$--${f2(_st['bits'])}$ bits, so no conclusion below turns on\nwhich accounting is used.",
      "s9 bar paragraph")

# ---------------------------------------------------------------- Table 4
rep("differ by up to $\\approx 0.1$ bits on the extreme rows, where $\\sigma$ is\ndisplayed to a single significant figure (cf.\\ Section 9.5).",
    "differ by up to $\\approx 0.1$ bits on the extreme rows, where $\\sigma$ is\nvery small (cf.\\ Section 9.5); the $\\geq$3 row retains no true edge at\nall, so its bits are $-\\infty$.",
    "table4 caption")
_t4rows = [
    ("molecule was a potent binder of $\\geq$1 target pre-cutoff & 0.9902 & 0.0062 & 0.2778 & -0.646",
     "potent_ge1"),
    ("molecule was a potent binder of $\\geq$2 targets pre-cutoff & 0.9935 & 0.0020 & 0.4444 & -1.703",
     "potent_ge2"),
    ("molecule was a potent binder of $\\geq$3 targets pre-cutoff & 0.9974 & 0.0006 & 0.5000 & -2.025",
     "potent_ge3"),
    ("molecule seen at all pre-cutoff & 0.9847 & 0.0066 & 0.3615 & -1.204",
     "mol_seen"),
    ("target hit-rate pre-cutoff $\\geq$ 0.5 & 0.0000 & 1.0000 & 0.1973 & 0.000",
     "tgt_hr_ge50"),
    ("target hit-rate pre-cutoff $\\geq$ 0.7 & 0.2264 & 0.7578 & 0.2005 & -0.030",
     "tgt_hr_ge70"),
    ("both: potent molecule AND tractable target & 0.9902 & 0.0062 & 0.2778 & -0.646",
     "both"),
]
for old_row, key in _t4rows:
    m = t4["rows"][key]
    label = old_row.split(" & ")[0]
    bits = "$-\\infty$" if not _m.isfinite(m["bits"]) else f3(m["bits"])
    rep(old_row,
        f"{label} & {f4(m['rho'])} & {f4(m['sigma'])} & {f4(m['p_prime'])} & {bits}",
        f"table4 {key}")

# ---------------------------------------------------------------- Section 9.1
_hr = t4["tgt_hitrate_pre"]
block("\\subsection{Relational priors supply no signal}",
      "not on any single row's bits.",
      f"""\\subsection{{Relational priors: no signal from molecules, some from targets}}

Not one molecule-side prior supplies positive evidence; the target side is
different. The rank AUC of the underlying features explains the split: mol
potent pre {f4(t4['aucs']['mol_potent_pre'])}, mol seen pre {f4(t4['aucs']['mol_seen_pre'])}, tgt potent pre
{f4(t4['aucs']['tgt_potent_pre'])}, tgt hitrate pre {f4(t4['aucs']['tgt_hitrate_pre'])} (0.5 denotes no signal). The
molecule-level guilt-by-association prior is indistinguishable from
chance. This corroborates, by an independent route, the companion
criterion paper's \\cite{{ghosh-criterion}} finding that the same cheap
prior underperforms random selection on this corpus. A target's
pre-cutoff hit-rate, by contrast, is the strongest single cheap feature
measured, and the tractability rows of Table 4 are its operating points:
selective because exactly one of the eight targets --- the hERG
counterscreen channel, pre-cutoff hit-rate {f4(_hr['CHEMBL240'])} --- falls below 0.5,
and worth ${f3s(t4['rows']['tgt_hr_ge70']['bits'])}$ bits at the 0.7 cut. Section 9.5 adds the
intervals: the molecule-level AUCs sit within noise of $0.5$, the
extreme molecule rows rest on very small retained counts, and the
tractability rows' edge-level intervals exclude zero --- though their
by-target bootstrap, over only 8 clusters, does not: the tractability
gain is one target deep.""",
      "s9.1 rewrite")

# ---------------------------------------------------------------- Section 9.2 + Table 5
block("Every structural descriptor supplies positive bits, unlike every relational",
      "artefact.",
      f"""Every structural descriptor supplies positive bits at its best cut. But
the best attainable value, ${f3s(t5['oracle']['bits'])}$ bits with hindsight-chosen
thresholds and an in-sample multivariate fit, still falls short of the
model-conditional bar by $\\approx {f2(bar['headline']['bits'] - t5['oracle']['bits'])}$ bits, and of the static bar by
${f3(bar['static']['bits'] - t5['oracle']['bits'])}$ bits. Section 9.5 shows its interval, $[{f2(t8['oracle']['bits_lo'])}, {f2(t8['oracle']['bits_hi'])}]$, lies entirely
below even the lowest plausible bar: the shortfall is not a sampling artefact.""",
      "s9.2 paragraph")
rep("Physicochemical descriptors, 15,545 edges with resolved structure.",
    f"Physicochemical descriptors, {cnt(t5['basis']['struct_post_edges'])} edges with resolved structure.",
    "table5 caption")
_t5rows = [
    ("MolWt & 0.6441 & 0.6842 & 0.5048 & 0.677", "MolWt"),
    ("MolLogP & 0.5689 & 0.5892 & 0.5005 & 0.285", "MolLogP"),
    ("TPSA & 0.6369 & 0.7015 & 0.5004 & 0.745", "TPSA"),
    ("NumHDonors & 0.5800 & 0.3641 & 0.7346 & 0.208", "NumHDonors"),
    ("NumHAcceptors & 0.6208 & 0.5320 & 0.6531 & 0.481", "NumHAcceptors"),
    ("NumRotatableBonds & 0.6343 & 0.6061 & 0.5842 & 0.569", "NumRotatableBonds"),
    ("RingCount & 0.5634 & 0.2247 & 0.8613 & 0.152", "RingCount"),
    ("NumAromaticRings & 0.5636 & 0.1917 & 0.8997 & 0.155", "NumAromaticRings"),
    ("FractionCSP3 & 0.5479 & 0.4455 & 0.6736 & 0.281", "FractionCSP3"),
    ("HeavyAtomCount & 0.6404 & 0.6293 & 0.5459 & 0.559", "HeavyAtomCount"),
    ("QED & 0.4012 & 0.6659 & 0.5012 & 0.585", "QED"),
    ("LipinskiViolations & 0.5859 & 0.0000 & 1.0000 & 0.000", "LipinskiViolations"),
    ("all descriptors (oracle, in-sample) & 0.6706 & 0.7234 & 0.5005 & 0.856", None),
]
for old_row, key in _t5rows:
    if key is None:
        m = t5["oracle"]
        label = "all descriptors (oracle, in-sample)"
    else:
        m = t5["descriptors"][key]
        label = key
    rep(old_row, f"{label} & {f4(m['auc'])} & {f4(m['rho'])} & {f4(m['sigma'])} & {f3(m['bits'])}",
        f"table5 {label}")
_orc = t5["oracle"]
_lv = t5["descriptors"]["LipinskiViolations"]
block("One row of Table 5 invites misreading and we flag it: the",
      "mandate (negative).",
      f"""One row of Table 5 invites misreading and we flag it: the
LipinskiViolations \\emph{{descriptor}}, swept as a score under the constraint
$\\sigma \\geq 0.50$, has its hindsight-optimal cut at the near-trivial one ---
retain every edge with at most three violations, ${f3s(_lv['bits'])}$ bits. Table 6 instead applies the canonical
\\emph{{rule}} itself as the filter, which forces the cut and loses ${abs(t6['lipinski_ro5']['bits']):.3f}$
bits. The two rows measure different objects: what the violation count is
worth as a score (a thousandth of a bit, at its best cut) versus what the rule costs as a
mandate (negative).""",
      "s9.2 lipinski note")

# ---------------------------------------------------------------- Section 9.3 + Table 6
rep("QED has AUC 0.4012, i.e.\\ inverted",
    f"QED has AUC {f4(t5['descriptors']['QED']['auc'])}, i.e.\\ inverted", "s9.3 qed auc")
rep("Section 9.5 shows all five verdicts are statistically\ndecisive at edge level: every interval excludes zero.",
    "Section 9.5 shows four of the five verdicts are statistically\ndecisive at edge level; Veber's interval includes zero, so that rule\nis harmful in point estimate only.",
    "s9.3 decisiveness")
_t6rows = [
    ("Lipinski Ro5 pass (0 violations) & 0.3089 & 0.5314 & -0.379", "lipinski_ro5"),
    ("MW $\\leq$ 500 & 0.1956 & 0.6391 & -0.332", "mw_le500"),
    ("QED $\\geq$ 0.5 (drug-like) & 0.4781 & 0.3884 & -0.426", "qed_ge05"),
    ("Veber (RotB $\\leq$ 10 and TPSA $\\leq$ 140) & 0.0816 & 0.8412 & -0.127", "veber"),
    ("lead-like (MW $\\leq$ 350 and LogP $\\leq$ 3) & 0.8981 & 0.0390 & -1.385", "leadlike"),
]
for old_row, key in _t6rows:
    m = t6[key]
    label = old_row.split(" & ")[0]
    rep(old_row, f"{label} & {f4(m['rho'])} & {f4(m['sigma'])} & {f3(m['bits'])}",
        f"table6 {key}")

# ---------------------------------------------------------------- Section 9.4 + Table 7
rep("Temporal holdout: trained on 19,645 pre-cutoff edges, applied to\n15,545 post-cutoff candidates.",
    f"Temporal holdout: trained on {cnt(t7['structure_only']['n_train'])} pre-cutoff edges with\nresolved structure, applied to {cnt(t7['structure_only']['n_test'])} post-cutoff candidates with\nresolved structure.",
    "table7 caption")
_so, _stt = t7["structure_only"], t7["structure_target"]
rep("structure only & 0.6339 & 0.5468 & 0.5049 & 0.5633 & 0.186 & 0.202",
    f"structure only & {f4(_so['auc_train'])} & {f4(_so['auc_test'])} & {f4(_so['honest']['rho'])} & {f4(_so['honest']['sigma'])} & {f3(_so['honest']['bits'])} & {f3(_so['oracle']['bits'])}",
    "table7 struct")
rep("structure + target & 0.6822 & 0.5892 & 0.5255 & 0.5747 & 0.276 & 0.322",
    f"structure + target & {f4(_stt['auc_train'])} & {f4(_stt['auc_test'])} & {f4(_stt['honest']['rho'])} & {f4(_stt['honest']['sigma'])} & {f3(_stt['honest']['bits'])} & {f3(_stt['oracle']['bits'])}",
    "table7 struct+tgt")
rep("The best honest value is 0.276 bits, against the oracle bound of 0.322 and a\nrequirement of 1.27--1.35 bits. 0 of 2 honest arms clear the bar.",
    f"The best honest value is {f3(_stt['honest']['bits'])} bits, against the oracle bound of {f3(_stt['oracle']['bits'])} and a\nrequirement of {f2(bar['headline']['bits'])}--{f2(bar['static']['bits'])} bits. 0 of 2 honest arms clear the bar.",
    "s9.4 best honest")
import pandas as _pd
_ep = _pd.read_csv(os.path.join(REBUILD, "data", "edges_post.csv"))
_dc = _pd.read_csv(os.path.join(REBUILD, "data", "descriptors.csv"),
                    usecols=["mol_id"])
_jak2_test = int(((_ep.target_id == "CHEMBL2971")
                  & _ep.mol_id.isin(set(_dc.mol_id))).sum())
_tr_so = _orc["bits"] - _so["oracle"]["bits"]
_ts_so = _so["oracle"]["bits"] - _so["honest"]["bits"]
_tr_st = _orc["bits"] - _stt["oracle"]["bits"]
_ts_st = _stt["oracle"]["bits"] - _stt["honest"]["bits"]
_frac = lambda b, d: round(100 * b / d)  # noqa: E731
block("\\textbf{Where the optimism was.} The three measurements decompose the gap",
      "against the static bar).",
      f"""\\textbf{{Where the optimism was.}} The three measurements decompose the gap,
and the two arms decompose it differently. For structure alone: fitting
in-sample gave ${f3s(_orc['bits'])}$ bits; refitting on the pre-cutoff era and
keeping a hindsight threshold gives {f3(_so['oracle']['bits'])}; choosing the threshold
honestly as well gives {f3(_so['honest']['bits'])}. The loss is again mostly temporal
transfer, {f3(_tr_so)} bits, against {f3(_ts_so)} for threshold selection; the
structure-only model's discrimination is weak in both eras and roughly
stable across the cutoff (AUC {f4(_so['auc_train'])} train, {f4(_so['auc_test'])} test). For
structure + target the decomposition inverts: the holdout oracle,
{f3(_stt['oracle']['bits'])} bits, \\emph{{exceeds}} the in-sample oracle, because target
identity is more informative in the test era than in the training era
(AUC {f4(_stt['auc_train'])} train, {f4(_stt['auc_test'])} test) --- plausibly because the panel's
post-cutoff volume concentrates on its most tractable target (JAK2:
{cnt(_jak2_test)} of {cnt(t7['structure_only']['n_test'])} test edges, pre-cutoff hit-rate
{f4(_hr['CHEMBL2971'])}). Honest threshold choice costs that arm {f3(_ts_st)} bits. A
constraint is only worth the bits it carries forward: the best honest
constraint carries {_frac(_stt['honest']['bits'], bar['headline']['bits'])}\\% of what the loop requires (against the
model-conditional bar; {_frac(_stt['honest']['bits'], bar['static']['bits'])}\\% against the static bar), and the
structure-only constraint {_frac(_so['honest']['bits'], bar['headline']['bits'])}\\% ({_frac(_so['honest']['bits'], bar['static']['bits'])}\\% against the static bar).""",
      "s9.4 decomposition")

# ---------------------------------------------------------------- Section 9.5
def f2s(x):
    return f"{x:+.2f}"


_sb = t5["basis"]
block("The original report of this study quoted bits to three decimals with no",
      "clustering caveat below applies to every one of them.",
      f"""Every interval below is computed from this study's own $2 \\times 2$ counts
on the stated basis: {cnt(cs['post_edges'])} post-cutoff edges for the relational rows
({cnt(cs['post_potent'])} true, {cnt(cs['post_wrong'])} wrong) and {cnt(_sb['struct_post_edges'])} structure-resolved edges
for the structure tables ({cnt(_sb['struct_post_true'])} true, {cnt(_sb['struct_post_wrong'])} wrong). \\emph{{Method.}} We
compute Wilson score intervals for $\\rho$ and $\\sigma$ separately and
propagate them to bits by the endpoint transformation
$[\\log_2(\\sigma_{{lo}}/(1-\\rho_{{lo}})), \\log_2(\\sigma_{{hi}}/(1-\\rho_{{hi}}))]$ --- a
conservative rectangle. AUC intervals use the Hanley--McNeil standard
error. All edge-level intervals treat edges as independent; because the
edge-level dataset is deposited with the code, the clustering correction
--- a cluster bootstrap by molecule and by target --- is computed and
reported below rather than deferred.""",
      "s9.5 intro")
block("\\caption{Edge-level 95\\% intervals for the headline quantities, computed",
      "on repeated molecules.}",
      """\\caption{Edge-level 95\\% intervals for the headline quantities, computed
from the study's deposited counts. All treat edges as independent and
are lower bounds on the true uncertainty: edges cluster on 8 targets and
on repeated molecules; the cluster bootstrap is reported in the text.}""",
      "table8 caption")


def _t8row(old, key, est=None):
    v = t8[key]
    e = est if est is not None else f3s(v["bits"])
    rep(old, f"{old.split(' & ')[0]} & {e} & $[{f3s(v['bits_lo'])}, {f3s(v['bits_hi'])}]$ & counts",
        f"table8 {key}")


rep("error rate $p$ & 0.1973 & $[0.191, 0.204]$ & counts",
    f"error rate $p$ & {f4(t8['p']['value'])} & $[{f3(t8['p']['ci'][0])}, {f3(t8['p']['ci'][1])}]$ & counts",
    "table8 p")
_t8row("Ro5 & -0.379 & $[-0.437, -0.321]$ & counts", "rule_ro5")
_t8row("MW $\\leq$ 500 & -0.332 & $[-0.376, -0.287]$ & counts", "rule_mw")
_t8row("QED $\\geq$ 0.5 & -0.426 & $[-0.506, -0.345]$ & counts", "rule_qed")
_t8row("Veber & -0.127 & $[-0.152, -0.099]$ & counts", "rule_veber")
_t8row("lead-like & -1.385 & $[-1.663, -1.110]$ & counts", "rule_leadlike")
_t8row("potent binder $\\geq$1 target (Table 4) & -0.646 & $[-1.496, +0.167]$ & counts",
       "potent_ge1")
_g3 = t8["potent_ge3"]
rep("potent binder $\\geq$3 targets (Table 4) & -2.025 & $[-4.241, -0.192]$ & counts",
    f"potent binder $\\geq$3 targets (Table 4) & $-\\infty$ & $[-\\infty, {f3s(_g3['bits_hi'])}]$ & counts",
    "table8 potent_ge3")
_t8row("target hit-rate $\\geq$ 0.7 (Table 4) & -0.030 & $[-0.071, +0.013]$ & counts",
       "tgt_hr_ge70")
_t8row("all descriptors, oracle (Table 5) & +0.856 & $[+0.749, +0.964]$ & $\\approx$ counts",
       "oracle")
_t8row("holdout structure + target, honest & +0.276 & $[+0.201, +0.352]$ & $\\approx$ counts",
       "holdout_struct_tgt")
_t8row("holdout structure only, honest & +0.186 & $[+0.113, +0.261]$ & $\\approx$ counts",
       "holdout_struct")
rep("AUC, mol seen pre (Section 9.1) & 0.4957 & $[0.484, 0.507]$ & Hanley--McNeil",
    f"AUC, mol seen pre (Section 9.1) & {f4(t8['auc_mol_seen']['value'])} & $[{f3(t8['auc_mol_seen']['ci'][0])}, {f3(t8['auc_mol_seen']['ci'][1])}]$ & Hanley--McNeil",
    "table8 auc")

_margins = sorted([abs(t8[k]["bits_hi"]) for k in
                   ("rule_ro5", "rule_mw", "rule_qed", "rule_leadlike")])
block("Three conclusions survive the intervals. First, the five canonical rules",
      "as Section 9.1 states.",
      f"""Three conclusions survive the intervals. First, four of the five
canonical rules are decisively harmful at edge level: their intervals
exclude zero, by margins of ${f2(_margins[0])}$--${f2(_margins[-1])}$ bits. The fifth, Veber's
rule, is indistinguishable from zero (${f3s(t8['rule_veber']['bits'])}$; interval
$[{f3s(t8['rule_veber']['bits_lo'])}, {f3s(t8['rule_veber']['bits_hi'])}]$): harmful in point estimate, unproven in either
direction. Second, the structure shortfall is not a sampling artefact:
the oracle interval $[{f2(t8['oracle']['bits_lo'])}, {f2(t8['oracle']['bits_hi'])}]$ lies entirely below
the lowest plausible bar. Third, the relational verdict splits by side.
The molecule rows are decisive at edge level --- the $\\geq$1-target
filter's interval $[{f2(t8['potent_ge1']['bits_lo'])}, {f2(t8['potent_ge1']['bits_hi'])}]$ excludes zero by a wide
margin, on retained counts of {t4['rows']['potent_ge1']['ret_true']} true and {t4['rows']['potent_ge1']['ret_wrong']} wrong edges --- and
the molecule-level AUC intervals bracket chance. The tractability
row's edge-level interval, $[{f2s(t8['tgt_hr_ge70']['bits_lo'])}, {f2s(t8['tgt_hr_ge70']['bits_hi'])}]$, excludes zero on
the positive side; the bootstrap paragraph below qualifies it.""",
      "s9.5 conclusions")
_ks = bar["kappa_sweep"]
block("\\textbf{Bar sensitivity.} The model-conditional bar depends on the schedule",
      "under every entry.",
      f"""\\textbf{{Bar sensitivity.}} The model-conditional bar depends on the schedule
slope $\\kappa$ of (\\ref{{eq:schedule}}). Solving the rescue condition across
$\\kappa$: $\\kappa = 0$ (static threshold) gives {f3(_ks['0.0']['bits'])} bits;
$\\kappa = 0.019$ gives {f3(_ks['0.019']['bits'])}; $\\kappa = 0.038$ (the operating point)
gives {f3(_ks['0.038']['bits'])}; $\\kappa = 0.057$ gives {f3(_ks['0.057']['bits'])}. The requirement is therefore
${f2(_ks['0.057']['bits'])}$--${f2(_ks['0.0']['bits'])}$ bits under any schedule in a $\\pm 50\\%$ band around the
operating point --- comfortably above the oracle supply under every entry.""",
      "s9.5 bar sensitivity")
_b = boot
block("\\textbf{Clustering, honestly.} The 15,564 edges cluster on only 8 targets,",
      "largest outstanding item in this repair.",
      f"""\\textbf{{Clustering.}} The {cnt(cs['post_edges'])} edges cluster on only 8 targets,
and molecules recur across edges; target-level features take at most 8
distinct values. The intervals above are therefore anti-conservative
for exactly the quantities a referee will ask about. With the
edge-level dataset deposited, the cluster bootstrap is computed here
rather than deferred (2,000 resamples, percentile intervals). By
molecule, the intervals track the edge-level ones closely (oracle
$[{f2s(_b['oracle']['by_molecule']['lo'])}, {f2s(_b['oracle']['by_molecule']['hi'])}]$; holdout structure + target
$[{f2s(_b['holdout_struct_tgt']['by_molecule']['lo'])}, {f2s(_b['holdout_struct_tgt']['by_molecule']['hi'])}]$; the potent-binder $\\geq$1 row
$[{f2(_b['potent_ge1']['by_molecule']['lo'])}, {f2(_b['potent_ge1']['by_molecule']['hi'])}]$), because few molecules recur across many edges.
By target --- only 8 clusters --- the intervals widen sharply: among
the rules, Ro5, MW $\\leq$ 500 and lead-like still exclude zero, but
QED's ($[{f2s(_b['rule_qed']['by_target']['lo'])}, {f2s(_b['rule_qed']['by_target']['hi'])}]$) and Veber's do not; the oracle's is
$[{f2s(_b['oracle']['by_target']['lo'])}, {f2s(_b['oracle']['by_target']['hi'])}]$; and the tractability row's is
$[{f2s(_b['tgt_hr_ge70']['by_target']['lo'])}, {f2s(_b['tgt_hr_ge70']['by_target']['hi'])}]$, which includes zero: with eight targets, whether the
tractability filter helps depends on which targets the panel happens
to contain --- here, on a single counterscreen channel (hERG) sitting
below the tractability line. The $\\geq$3-target row retains no true
edge, so its bits are $-\\infty$ and no bootstrap interval exists:
every resample is degenerate in the same way.""",
      "s9.5 clustering")

# ---------------------------------------------------------------- Discussion + caveats
block("The negative result is the useful one. The accounting frames a sharp",
      "rather than a vague appeal to domain expertise.",
      """The negative result is the useful one. The accounting frames a sharp
expectation --- the bits must come from genuine structural knowledge rather
than from the knowledge graph's topology --- and the measurement sharpens
it: molecular topology supplies nothing, target-level tractability
supplies a little, the standard rules supply less than nothing, and
two-dimensional structure supplies roughly two fifths of what is
required even under oracle conditions; the best honest learned
constraint, which adds target identity to structure, supplies roughly
two thirds. The residual is a concrete target
--- binding-site geometry, docking, or a learned structure--activity model
--- rather than a vague appeal to domain expertise.""",
      "discussion para 1")
block("\\item The corpus covers 8 kinase and oncology targets; target-level",
      "specific to this therapeutic area.",
      """\\item The corpus covers 8 high-volume human single-protein targets ---
three kinases (VEGFR2, EGFR, JAK2), two ion channels (hERG, Nav1.7),
two GPCRs (cannabinoid receptor 2, dopamine D2) and an aspartyl
protease (BACE1) --- selected by the pre-registered volume rule of the
Reproducibility section; target-level features therefore take few
distinct values, and target-level conclusions are specific to this
panel.""",
      "caveat 1")
block("\\item The intervals of Section 9.5 treat edges as independent and are lower",
      "(a cluster bootstrap needs the edge-level data).",
      """\\item The edge-level intervals of Section 9.5 treat edges as
independent; the cluster bootstrap reported there is the corrective,
and its by-target intervals, over only 8 clusters, remain wide.""",
      "caveat 6")

# ---------------------------------------------------------------- Reproducibility
_tlist = ", ".join(f"{t['target_id']} ({t['pref_name']})"
                   for t in t8t["targets"])
block("All numbers regenerate from the scripts accompanying this manuscript:",
      "reimplementing it.",
      f"""Every number in Section 9 regenerates from the rebuild package
deposited with this manuscript: \\texttt{{build\\_corpus.py}} (the corpus,
from the pinned ChEMBL 36 extract deposited alongside it),
\\texttt{{descriptors.py}} (RDKit descriptors), \\texttt{{measure\\_relational.py}}
(Table 4 and the feature AUCs), \\texttt{{measure\\_structure.py}} (Tables 5--6),
\\texttt{{holdout.py}} (Table 7) and \\texttt{{intervals.py}} (the bar, Table 8 and
the cluster bootstrap), sharing \\texttt{{metrics.py}} and \\texttt{{bar.py}};
\\texttt{{validate.py}} recomputes every printed Section 9 number from the
deposited artifacts (edge lists, descriptors, model scores) and diffs
them against this manuscript. The design was fixed before execution in
a pre-registration deposited with the package: ChEMBL release 36;
document-year cutoff 2018, an edge's era being its (target, compound)
pair's first-appearance year and pre-cutoff potency the maximum over
pre-cutoff activities only; potency threshold pChEMBL $\\geq 6.0$; and, as
targets, the eight human single-protein targets with the most
pre-cutoff edges (ties broken by post-cutoff edge count, then ChEMBL
ID): {_tlist}. ``Tractable target'' in Table 4 means pre-cutoff
hit-rate $\\geq 0.5$. The numbers in Sections 3--8 are arithmetic on the
inputs stated there or imported from the companion manuscripts, as
Section 3.2 details; the simulation reuses the companion paper's
simulator rather than reimplementing it.""",
      "reproducibility main")
block("\\textbf{Reproducibility gaps to be completed by the author.} The following",
      "simulator operating point behind the 38.101 figure of Section 7.",
      """\\textbf{Reproducibility gaps remaining.} The following items concern
the companion manuscripts and remain open; this manuscript does not
guess them: (1) citable forms (titles, preprint identifiers) for the
two companion manuscripts \\cite{ghosh-throughput, ghosh-criterion};
(2) the $(H, V, R)$ values behind Table 3's two governance regimes and
that pipeline's threshold schedule; (3) the
simulator operating point behind the 38.101 figure of Section 7.""",
      "reproducibility gaps")
block("ChEMBL is a public resource accessed through the keyless EBI REST API; the",
      "Caches are included for offline\nreproduction.",
      """The study's data derive from ChEMBL release 36, a public resource
(EBI), pinned by the release checksums recorded in the deposited
package. The package --- extraction and measurement code, the
extracted activity and target tables, edge lists, descriptors and
model scores --- accompanies this manuscript and regenerates every
Section 9 number offline.""",
      "data availability")

with open(DST, "w") as f:
    f.write(tex)
print(f"{len(LOG)} replacements applied")
for entry in LOG:
    print(" ", entry)
print("wrote", DST)
