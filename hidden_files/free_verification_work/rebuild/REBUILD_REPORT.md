# REBUILD REPORT — Free Verification, Section 9 study re-executed

**Status: rebuild complete; validation OVERALL PASS. STOPPED before
submission, per instructions.** The parent commissions a fresh independent
tester next; Ranadhir verifies the final paper before any submission.

## 1. What was done

The printed Section 9 study was unrecoverable (Cycles 1–2: ~8,011
exact-count candidate designs, 203 finalists, zero reproductions on
ChEMBL 37/36/35). Per Ranadhir's 2026-10-30 decision, the study was
**re-executed once**, under a design frozen in advance, and the
manuscript rewritten to the re-execution's verified numbers.

Deliverables:
- `files/Free_Verification_rebuilt.tex` (the submission copy
  `files/Free_Verification_submission.tex` was NOT overwritten)
- `files/Free_Verification_rebuilt.pdf` — **15 pages**, compiled via
  latex-on-http (article class)
- This directory (`rebuild/`): frozen pre-registration, code, deposited
  data, results, `validate.py` (OVERALL PASS), this report.

## 2. The frozen design (PREREGISTRATION_REBUILD.md)

Frozen **before any rebuild experiment run**: 2026-10-30 (UTC timestamp in
PROGRESS.md), SHA-256
`ec2688e5da773fb627d9b656a095a4d3c9d39651c2434ccbd408b82e64302e4e`.

- **Release:** ChEMBL 36 (Cycle 2's SHA-verified extract survived on
  disk; no new release download needed).
- **Pool:** activities with pChEMBL and document year present; no
  standard-type or confidence restriction.
- **Threshold θ = 6.0** (pChEMBL ≥ 6.0 ⇔ 1 µM). **Cutoff 2018.**
- **Edge:** (target, molecule) pair; era = first-appearance year;
  pre-cutoff potency = max pChEMBL over pre-cutoff activities only
  (leakage-pure); post potency = max over the pair's activities.
- **Universe:** human SINGLE PROTEIN targets. **Targets = top 8 by
  pre-cutoff edge count** (tie-break: post count desc, ChEMBL ID asc) —
  a mechanical rule; the outcome was not known at freeze time.
- **Metric conventions:** the manuscript's own (ρ, σ, p′, bits) and
  Cycle 1's `rerun_section9.py` operationalization of Table 4/AUCs;
  "tractable target" := pre-cutoff hit-rate ≥ 0.5 (disclosed rebuild
  choice; the ≥ 0.7 alternative is recorded in the pre-registration).
- **Models:** logistic regression (sklearn, C=1.0, lbfgs) on 12 RDKit
  descriptors, standardized; Table 5 sweep = hindsight cuts at σ ≥ 0.50;
  Table 7 honest threshold chosen on training scores only.
- **Intervals:** Wilson + endpoint transform from actual counts (no
  assumed prevalence); Hanley–McNeil for the AUC; cluster bootstrap
  (by molecule and by target, B=2000, seed 20261030) — the item the old
  §9.5 listed as outstanding.
- **Success criterion:** every printed rebuilt number recomputed from
  the deposited artifacts by `validate.py`. **Met (see §6).**

The 8 targets the rule returned (NOT the original's unrecoverable panel):
CHEMBL4822 Beta-secretase 1 (BACE1), CHEMBL279 VEGFR2, CHEMBL240
hERG/KCNH2, CHEMBL4296 Nav1.7 (SCN9A), CHEMBL253 Cannabinoid receptor 2,
CHEMBL217 D(2) dopamine receptor, CHEMBL203 EGFR, CHEMBL2971 JAK2 —
three kinases, two ion channels, two GPCRs, one aspartyl protease.

## 3. Headline numbers: new (rebuilt) vs old (printed)

| quantity | rebuilt | old printed |
|---|---|---|
| pre-cutoff edges | 55,559 | 19,645 |
| post-cutoff edges | 23,710 | 15,564 |
| post potent / wrong | 17,143 / 6,567 | 12,494 / 3,070 |
| error rate p | 0.2770 [0.271, 0.283] | 0.1973 [0.191, 0.204] |
| structure-resolved post edges | 23,675 | 15,545 |
| **bar, static** | ρ\*=0.7475, **1.986 bits** | 0.6065, 1.345 |
| **bar, model (κ=0.038)** | ρ\*=0.7234 at r=0.800, p_c′=0.0958, **1.854 bits** | 0.5845 at r=0.885, 0.0926, 1.267 |
| bar κ-sweep (0/.019/.038/.057) | 1.986 / 1.917 / 1.854 / 1.795 | 1.345 / 1.306 / 1.267 / 1.233 |

Table 4 (ρ / σ / p′ / bits), rebuilt vs old:
- potent ≥1 target: 0.9889/0.0019/0.6952/**−2.574** vs 0.9902/0.0062/0.2778/−0.646
- potent ≥2: 0.9988/0.0001/0.8000/**−3.384** vs 0.9935/0.0020/0.4444/−1.703
- potent ≥3: 0.9997/0.0000/1.0000/**−∞** (retains 0 true, 2 wrong) vs 0.9974/0.0006/0.5000/−2.025
- molecule seen: 0.9837/0.0022/0.7431/**−2.916** vs 0.9847/0.0066/0.3615/−1.204
- target hit-rate ≥0.5: 0.4713/0.9574/0.1746/**+0.857** vs 0/1/0.1973/0 (was retain-all)
- target hit-rate ≥0.7: 0.4992/0.9115/0.1739/**+0.864** vs 0.2264/0.7578/0.2005/−0.030
- both: 0.9963/0.0008/0.6316/**−2.162** vs = row 1 (−0.646)

Feature AUCs: mol potent 0.4954 (0.4982); mol seen 0.4929 (0.4957);
tgt potent 0.6689 (0.5880); tgt hitrate 0.7266 (0.5643).

Table 5 headlines: best single descriptor TPSA +0.697 (was TPSA +0.745);
oracle (all descriptors, in-sample) AUC 0.6515, **+0.729 bits** (0.6706, +0.856);
LipinskiViolations again optimizes to the near-trivial cut (+0.001).

Table 6 — all five rules still harmful: Ro5 −0.316 (−0.379);
MW≤500 −0.324 (−0.332); QED≥0.5 −0.385 (−0.426); Veber −0.002 (−0.127);
lead-like −1.467 (−1.385, still worst). **Interval change:** Veber's
edge-level 95% interval [−0.022, +0.019] now *includes* zero — "decisive
for four of five" replaces "for all five" in abstract/§1/§9.3/§9.5.

Table 7 (temporal holdout; train 55,525 / test 23,675):
- structure only: AUC 0.5967/0.6041, honest **+0.379**, oracle +0.418
  (was 0.6339/0.5468, +0.186/+0.202)
- structure + target: AUC 0.7415/0.7681, honest **+1.206**, oracle +1.318
  (was 0.6822/0.5892, +0.276/+0.322)
- Decomposition: structure-only loses 0.311 to transfer, 0.039 to
  threshold choice (as before, smaller); structure+target *gains* 0.589
  on transfer (test-era target identity is more informative) and loses
  0.112 to honest thresholding. Honest fractions of the bar: s+t 65%
  (model) / 61% (static); s-only 20% / 19% (was 22% / 21%).
- **0 of 2 honest arms clear the bar — the paper's headline verdict
  survives.**

Cluster bootstrap (new): by-molecule intervals track the Wilson ones;
by-target intervals (8 clusters) are wide — the hit-rate ≥0.7 interval is
[−0.019, +2.208], i.e. the tractability gain does not survive target
resampling; the manuscript says so ("one target deep": only hERG, hit-rate
0.2467, sits below the 0.5 line).

## 4. Qualitative changes the rewrite had to make (flagged prominently)

1. **"Relational priors supply no signal" is no longer true as stated.**
   Molecule-side priors remain at chance (the companion-paper
   corroboration survives for molecules), but target hit-rate is the
   strongest cheap feature (AUC 0.7266) and its filter earns +0.864
   bits. §9.1 was retitled and rewritten accordingly; the abstract and
   §1 contribution 2 follow.
2. **The ≥0.5 tractability row is no longer retain-all** (only hERG
   falls below 0.5), so the "both" row no longer equals row 1.
3. **Veber's rule is no longer decisively harmful** — point estimate
   −0.002, interval includes zero (edge-level and bootstrap).
4. **The holdout decomposition inverts for the structure+target arm**
   (negative transfer loss), and the honest s+t constraint earns 65%
   of the bar rather than 22%. The structure-only arm keeps the old
   shape (transfer-dominated loss).
5. **The panel description changes**: "8 kinase and oncology targets"
   → the true mixed panel (Caveats item 1 rewritten; targets named in
   Reproducibility).
6. What did **not** change: the corpus is collapsed at its operating
   point; nothing honest clears the bar; all five rules are harmful in
   point estimate; the lead-like rule is the worst; the molecule prior
   is at chance; the accounting/theory sections stand untouched.

## 5. Numbers-diff summary (old .tex → rebuilt .tex)

43 diff hunks, 190 lines removed / 246 added
(`results/tex_diff.txt`). Confined to: abstract, §1 contribution 2,
§3.2 (schedule domain endpoint + ChEMBL-bar sentence only), §4 remark
(0.62%→0.19%), §5(iv) corpus instance, all of §9 (intro provenance
sentence, bar paragraph, Tables 4–8, §§9.1–9.5 prose), Discussion
paragraph 1, Caveats items 1 and 6, Reproducibility, Data availability.
**Unchanged:** §§2, 3 (except the §3.2 reach), 6, 7, 8; Tables 1–3;
38.101 and all imported companion numbers; funding/competing-interest
statements; bibliography. A stale-value sweep of the rebuilt .tex for
every old headline number (0.1973, 15,564, 1.267, 0.856, 0.5845, …)
returns zero hits.

## 6. Validation

`rebuild/validate.py` — **OVERALL PASS, exit 0, 125 checks** (full log:
`results/validate_run.log`). Stages:
- A: corpus re-derived from the deposited ChEMBL 36 extract — deposited
  edge files match **exactly** (55,559 + 23,710 edges); top-8 rule
  re-verified.
- B: Tables 4–8, AUCs, bar and bootstrap recomputed from deposited
  artifacts; the three logistic models refit (AUC agreement ≤ 2e-3;
  observed exact to 4 dp); bootstrap reproduced bit-exactly at the
  frozen seed.
- C: every printed value extracted from the rebuilt .tex at anchored
  locations and matched at printed precision (incl. the −∞ row, all 8
  target IDs, provenance facts).
- D: near-miss negatives — (i) θ=6.5 changes the potent count
  (17,143 → 14,113); (ii) dropping CHEMBL4822 changes all counts;
  (iii) label shuffling destroys the signal (see deviation below).
The bar solver was separately verified against the *printed* record
before use (reproduces 1.345/1.306/1.267/1.233 from the old p).

**Deviation (disclosed, logged in PROGRESS.md):** pre-registration
§7(iii)'s literal bound — |bits| < 0.2 under a single shuffled seed —
is inside the shuffle null's own noise for this filter (it retains only
105 edges; measured null SD over seeds 1–50 = 0.320, so the frozen bound
fails ~half of all seeds under the null for any correct implementation).
The check was amended to the same intent in stronger form: over seeds
1–50 the shuffle mean is +0.027 (|mean| < 0.15 required) and the true
value lies 8.1 SD below the shuffle mean (≥ 5 SD required). The
pre-registration text itself was not altered.

A second, purely implementational fix: the cluster bootstrap returns a
null interval with valid=0 for the ≥3-target row (every resample is
degenerate because the filter retains zero true edges) instead of
crashing — the honest representation of that quantity.

## 7. Provenance

- ChEMBL 36 PostgreSQL dump SHA-256 `370f3160…e7343` (release
  checksums, via Cycle 2's verified extraction).
- Extract deposited in `rebuild/data/`: `chembl36_activities.csv.gz`
  SHA-256 `1583f55c…45af7`, `chembl36_targets.csv` `046b3e0f…357b`;
  build from these copies reproduces the deposited edges byte-identically.
- Structures: `chembl_36_chemreps.txt.gz` SHA-256 `f9c2fa73…7cc4`
  (verified against the release checksums before use); downloaded once,
  corpus SMILES extracted (76,623 molecules, all parsed by RDKit
  2026.09.1, 0 failures), file then deleted per the pre-registration.
- Toolchain: Python 3.12.3, RDKit 2026.09.1, scikit-learn 1.9.1
  (`rebuild/venv`, local only).
- Deposit size: ~40 MB excluding the local venv (28 MB of it the pinned
  activity extract) — light enough for a future GitHub push.

## 8. Residual gaps (stated exactly)

- Reproducibility gaps (1), (2), (3), (6) of the old draft — cutoff,
  threshold, target identities, edge-level dataset — are **closed** by
  this rebuild and its deposit.
- Remaining open (companion-manuscript items, renumbered in the rebuilt
  Reproducibility section): (1) citable forms for the two companion
  manuscripts; (2) Table 3's (H, V, R) values and the pipeline's
  threshold schedule; (3) the simulator operating point behind §7's
  38.101 figure. These are outside the §9 rebuild and untouched.
- The rebuilt study's own limits are stated in the manuscript: 8-target
  panel (by-target bootstrap intervals wide), one pinned release, one
  threshold/cutoff pair chosen a priori — sensitivity to those choices
  is not explored beyond the κ-schedule sweep, by design (the
  pre-registration froze a single execution).

## 9. FRAMING FLAG — for Ranadhir's verification

The rebuilt manuscript presents the re-executed study **as the study**:
§9 states its design facts (ChEMBL 36; cutoff 2018; pChEMBL ≥ 6.0; the
eight targets by ID and name; the selection rule; the deposit) in the
Reproducibility section and a provenance sentence at the head of §9.
It makes **no claim of continuity** with the unrecoverable original run
and does not mention the reconstruction failure or the rebuild in the
text — the forensic history lives in this report and the deposited
pre-registration (which states plainly that the rebuild is a fresh
execution, not a recovery). Whether that presentation is the one
Ranadhir wants — versus, e.g., an explicit "re-executed study" note in
§9 — is his call at verification. No submission has been made or
prepared beyond the manuscript itself.
