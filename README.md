# Free Verification — Rebuild and Reproducibility Package

**Paper:** Ranadhir Ghosh, *How Much Is Domain Knowledge Worth? Pricing
Hypothesis-Space Constraints in Bits and Auditing Them on a Dated Corpus*
(2026).
**Submission context:** replication package accompanying the manuscript,
currently under submission to *Pattern Analysis and Applications*
(Springer).
**Primary deposit:** Zenodo, DOI
[10.5281/zenodo.24487643](https://doi.org/10.5281/zenodo.24487643) — the
primary deposit of record; this repository mirrors the package's code,
processed data, results and validators for unarchived access.

**What is not in this repository:**

- The raw ChEMBL 36 activity extract
  (`hidden_files/free_verification_work/rebuild/data/chembl36_activities.csv.gz`)
  is in the Zenodo deposit, not in this repository.
- The two superseded manuscript drafts (`manuscript/Free_Verification_FIX.tex`
  and `files/Free_Verification_rebuilt.tex`) are in the Zenodo deposit, not
  here; the layout and validation references to those paths below resolve
  to the deposit copies.

---

# Free Verification — Rebuild and Reproducibility Package

**Author:** Ranadhir Ghosh (ORCID 0009-0001-5439-4258)
**Licence:** Creative Commons Attribution 4.0 International (CC BY 4.0)
**Version:** 2.0 (2026-12-07) — adds the Panel-2 (§9.6) structure-completion
artefacts and their independent validator; all Version 1.0 files are carried
over byte-identical (verify against `MANIFEST.sha256`).

## What this deposit is

This package is the complete rebuild and reproducibility record for the
manuscript:

> Ranadhir Ghosh, *How Much Is Domain Knowledge Worth? Pricing
> Hypothesis-Space Constraints in Bits and Auditing Them on a Dated
> Corpus* (2026). Manuscript source deposited at `manuscript/` in this
> package; the manuscript is under submission and carries no venue
> identifier yet.

The study prices binary hypothesis-space constraints (domain-knowledge
filters) in bits — the positive likelihood ratio of each constraint read
as a diagnostic test — and audits them on a dated corpus of 23,710
post-cutoff ChEMBL hypotheses (measured error rate p = 0.2770). Headline
findings the package regenerates: the target-tractability filter earns
+0.857 bits (achieved error rate 0.1746); all five canonical
drug-likeness rules are harmful in point estimate (negative bits); the
best honest constraint lowers the error rate only to 0.1424 and the
oracle descriptor bound only to 0.1877 — so no measured constraint
rescues a discovery loop whose productivity threshold lies below 0.142,
and none reaches one below 0.188 even under oracle conditions.

Every number printed in the manuscript's Section 9 regenerates from the
artefacts in this package, offline, and the package validator diffs the
recomputation against the printed values.

## Layout

The directory layout mirrors the layout the validator was written
against (it resolves the rebuilt manuscript source by relative path),
so the package runs unmodified after extraction:

```
free_verification_rebuild_package/
  README.md                     this file
  LICENSE.txt                   CC BY 4.0 licence note
  MANIFEST.sha256               SHA-256 of every other file in the package
  manuscript/
    Free_Verification_FIX.tex   the fixed manuscript source (2026-11-23)
    figures/                    Figures 1-3 (PDF + PNG)
    make_figs.py                figure generation from results/ JSONs
  files/
    Free_Verification_rebuilt.tex   the rebuilt manuscript the validator
                                    diffs its recomputation against
  hidden_files/free_verification_work/
    rebuild/
      PREREGISTRATION_REBUILD.md      design frozen before execution
      PREREGISTRATION_REBUILD.md.sha256
      REBUILD_REPORT.md, FIX2_REPORT.md
      validate.py                     the package validator (126 checks)
      code/                           measurement + audit code (below)
      data/                           ChEMBL 36 extract + derived tables
      results/                        deposited results JSONs
    companion_deposit/
      verify_breakevens.py            independent recomputation of the
                                      manuscript's Section 9.5 sensitivity
                                      arithmetic
```

## How to regenerate each printed number

Environment used for the deposited runs: Python 3.12.3, numpy 1.26.4,
pandas 2.1.4, scipy 1.11.4, scikit-learn 1.9.1, RDKit 2026.09.1. Any
environment with those libraries at compatible versions will do; no
network access is needed.

From the extracted package root:

1. **Full validation (Sections 9 numbers, corpus, near-miss negatives):**

   ```
   python hidden_files/free_verification_work/rebuild/validate.py
   ```

   Stage A re-derives the corpus from the deposited ChEMBL 36 extract
   (`data/chembl36_activities.csv.gz`, `data/chembl36_targets.csv`) and
   compares it exactly against the deposited edge lists; Stage B
   recomputes Tables 4–8, the AUCs and the bar from the deposited edge
   lists, descriptors and model scores, and reproduces the cluster
   bootstrap exactly (frozen seed); Stage C diffs the recomputation
   against the values printed in `files/Free_Verification_rebuilt.tex`;
   Stage D runs near-miss negative controls that must *fail* to agree.
   Exit 0 and `OVERALL PASS` (126 checks) only if every stage passes.

2. **The bar function and the rescue ceilings (Sections 3 and 9.5 of the
   fixed manuscript):**

   ```
   python hidden_files/free_verification_work/rebuild/code/rescue_ceilings.py
   ```

   Regenerates B(p_c) on its grid (cross-checked against
   `results/bar.json`) and every headline constraint's achieved error
   rate (rescue ceiling) from the deposited per-table `p_prime` fields.

3. **Independent sensitivity recomputation (Section 9.5 breakevens
   0.142 / 0.188):**

   ```
   python hidden_files/free_verification_work/companion_deposit/verify_breakevens.py
   ```

4. **Manuscript:** compile `manuscript/Free_Verification_FIX.tex` with
   any LaTeX engine (the deposited copy was built with Tectonic);
   figures are read from `manuscript/figures/` and were generated by
   `manuscript/make_figs.py` from `rebuild/results/` JSONs.

Individual measurement scripts (`rebuild/code/`): `build_corpus.py`
(corpus), `descriptors.py` (RDKit descriptors), `extract_smiles.py`,
`measure_relational.py` (Table 2, feature AUCs), `measure_structure.py`
(Tables 3–4), `holdout.py` (Table 5), `intervals.py` (bar, Table 6,
cluster bootstrap), sharing `metrics.py` and `bar.py`.

## Panel 2 — the §9.6 structure completion (added in Version 2.0)

The manuscript's §9.6 reports the structure family recomputed on the
completed second panel (45,000 molecules; the 2026-12-07 completion of the
Panel-2 structure basis). Its artefacts are deposited under:

```
hidden_files/paper_fv_work/run_2026-12-07/structure_completion/
  COMPLETION_REPORT.md      the completion run's report (design, results,
                            §8 SHA-256 artefact inventory)
  code/                     extraction, descriptor, completion and
                            validation code for Panel 2
  data/                     completed SMILES set, descriptors, molecule-set
                            accounting, deposited model scores
  results/                  Tables 5–8 (Panel 2), bar, bootstrap, join checks
  logs/                     run logs, incl. validate_completion.log and the
                            MD5/SHA-256 file inventories
  download/                 ChEMBL re-download checksums (provenance)
```

The Panel-2 edge lists the completion validator reads
(`edges_pre.csv`, `edges_post.csv` for the second corpus) are deposited at
`hidden_files/improvement_2026-12-05/free_verification/second_corpus/data/`,
the relative path the validator resolves them from, so the validator runs
unmodified from the extracted package.

**Panel-2 validation (§9.6 numbers):**

```
python hidden_files/paper_fv_work/run_2026-12-07/structure_completion/code/validate_completion.py
```

`validate_completion.py` is an independent validator, written fresh for the
completion run; it imports nothing from the Panel-1 pipeline. It re-derives
the post/pre structure resolution rates, p2, the static bar, the descriptor
sweeps, the canonical rules, both holdout arms and every structure rescue
ceiling from the deposited Panel-2 artefacts and raw counts, and exits 0
with `OVERALL PASS` (15/15 checks) only if every check passes. Together,
`rebuild/validate.py` (Panel 1, §§9.1–9.5) and `validate_completion.py`
(Panel 2, §9.6) form this package's validation path: every headline number
in the manuscript's Section 9 regenerates from the deposited artefacts.

## D1 comparison-table artefacts (added in Version 2.0)

The Boopathy-style bits-accounting comparison applied to the same corpus
(the manuscript's comparison table) is deposited at
`hidden_files/paper_fv_work/run_2026-12-07/cures/d1_boopathy/`:
`boopathy_analogue.py` (the computation), `comparison_table.csv` and
`results.json` (its outputs), and `run_log.txt` (its run record, including
the gate that first reproduces the deposited Panel-1 numbers). All of its
inputs are in this package (`rebuild/` data and results, and the Panel-2
`structure_completion/results/`). Note: as authored, the script names its
input directories by absolute workstation path; the deposited outputs are
the verifiable artefacts, and the inputs it consumed are the deposited
copies named above.

## Design provenance

The study design was fixed before execution in
`rebuild/PREREGISTRATION_REBUILD.md` (SHA-256
`ec2688e5da773fb627d9b656a095a4d3c9d39651c2434ccbd408b82e64302e4e`):
ChEMBL release 36; document-year cutoff 2018; potency threshold
pChEMBL ≥ 6.0; targets = the eight human single-protein targets with
the most pre-cutoff edges (ties broken by post-cutoff edge count, then
ChEMBL ID). `REBUILD_REPORT.md` and `FIX2_REPORT.md` record the
re-execution and the post-tester corrections.

## Data provenance and known limits

All study data derive from **ChEMBL release 36** (European
Bioinformatics Institute, EMBL-EBI), a public resource; the deposited
extract is pinned by the checksums recorded in the pre-registration.
No human-subjects or personal data are involved.

One limit, stated in the manuscript itself (Reproducibility section,
"Reproducibility gaps remaining"): the manuscript's Annex reuses an
unpublished companion throughput model's outputs as *labelled,
model-conditional illustrations*. Those companion artefacts are not
part of this package and are not load-bearing: no headline claim
depends on them, and every headline number regenerates from the
artefacts deposited here (see `verify_breakevens.py`, which states
exactly what it does and does not verify).
