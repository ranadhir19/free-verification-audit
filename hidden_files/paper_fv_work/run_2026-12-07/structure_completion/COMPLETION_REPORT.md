# COMPLETION REPORT — Panel-2 structure-family completion (Free Verification)

**Run:** 2026-12-07/08, under `DESIGN_RECORD_PANEL2_STRUCTURE_COMPLETION_2026-12-07.md`
(frozen before any download or Panel-2 structure number on the completed
basis existed). $0 spend; local compute only; no submissions, no journal
contact, nothing pushed anywhere; **no manuscript was edited**.

**Outcome: the completion ran end to end. No kill criterion fired.**
Independent validation: **OVERALL PASS**. Join rule (design record §3),
structure family: **both conditions hold** (details in §7 below, with the
relational caveat stated exactly as the record's honesty rider requires).

## 1. What ran, in execution order

1. **Download (K1).** `checksums.txt` fetched from the ChEMBL 36 release
   directory (`https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_36/`);
   the official entry for `chembl_36_chemreps.txt.gz` is SHA-256
   `f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4`.
   The 286,873,029-byte file was downloaded to `download/` (a runtime
   restart killed the first transfer at 213,615,746 bytes; a logged
   resume loop completed it — `logs/download_resume.log`). Final size
   exactly 286,873,029 bytes; `sha256sum -c` against the official
   checksums line: **OK** (`logs/k1_checksum_verification.log`). K1 PASS.
2. **Extraction.** Missing set built from the deposited Panel-2 edge
   files minus deposited `smiles.csv`: 45,051 distinct Panel-2 molecules,
   843 already deposited, **44,208 missing**. Stream-extraction
   (`code/extract_smiles_p2.py`, `extract_smiles.py` logic) retained
   **44,157** with canonical SMILES; **51** molecule IDs were not found
   in chemreps or had an empty canonical_smiles field (counted, listed
   implicitly by set difference in `data/panel2_molecule_sets.json`;
   never imputed). Output `data/smiles_p2_missing.csv`. The bulk `.gz`
   was then deleted (2026-12-08 04:08 UTC, `logs/bulk_download_deleted.log`);
   checksums and logs kept.
3. **K2 instrument reproduction check.** Descriptors recomputed for the
   843 overlap molecules from deposited SMILES with the identical
   `descriptors.py` logic in the rebuild venv (RDKit 2026.09.1):
   10,116 cells (843 × 12) compared against deposited `descriptors.csv`.
   **All 10,116 match at the pipeline's printed precision (6 dp)**;
   9,102 are bit-exact; the largest absolute difference anywhere is
   1.14e-13 (MolWt), i.e. last-ulp CSV round-trip noise on the five
   continuous descriptors; all seven integer descriptors are exact
   (843/843 each). No parse failures. **K2 PASS** — no instrument or
   version drift (`logs/k2_reproduction_check.json`).
4. **Descriptors.** Identical logic over the completed SMILES set
   (843 deposited + 44,157 extracted = 45,000 molecules):
   `data/descriptors_p2.csv` in the deposited schema, **45,000 parsed
   OK, 0 RDKit parse failures** (`results/descriptors_p2_meta.json`).
5. **Measurement.** Panel-2 structure arms re-run through the identical
   2026-12-05 pipeline logic (`code/panel2_structure_completion.py` —
   `panel2_run.py`'s structure path; metrics/bar imported from
   `rebuild/code`, not re-implemented), changing only the descriptors
   input. Frozen sweep σ ≥ 0.50 / retained wrong ≥ 1; five canonical
   rules untuned; holdout honest/oracle arms; bar on p₂; stage 2
   (`code/panel2_intervals_completion.py`) added Wilson endpoint-
   propagation intervals, cluster bootstrap (B = 2000, seed 20261030,
   by molecule and by target) and Lemma-1 rescue ceilings. Relational
   arms were NOT re-run; their 2026-12-05 numbers stand.
6. **Independent validation** (§6 below): **OVERALL PASS**.

## 2. Resolution rates (K3)

| basis | resolved | total | rate |
|---|---|---|---|
| post edges | 10,896 | 10,922 | **0.9976** |
| pre edges | 42,057 | 42,082 | **0.9994** |

(2026-12-05 resolved-subset basis was 178/10,922 = 0.0163.) K3's 50%
floor is cleared by a wide margin: the structure arms are now a
full-panel measurement, not a resolved-subset measurement.
Structure-basis post counts: 8,072 potent / 2,824 wrong; structure-basis
p = 0.259178 (full-basis p₂ = 0.259018, unchanged).

## 3. Headline numbers (printed precision, completed basis)

- p₂ = **0.259018** (95% Wilson CI [0.251, 0.267], n = 10,922) — unchanged.
- Static bar **B₂(0.0882) = 1.8535 bits** (ρ* = 0.7233) — unchanged.
- **Best honest arm (structure + target holdout): bits = +0.8702,
  p′₂ = 0.1606** (AUC train 0.7040 / test 0.6739; honest cut 0.843151 ≥
  from the frozen sweep on 42,057 training edges; Wilson bits CI
  [+0.763, +0.979]; cluster bootstrap by molecule [+0.790, +0.961],
  by target [+0.405, +1.274]). On the 178-edge subset this arm read
  +0.134 bits / p′ 0.2143.
- Structure-only holdout, honest: bits = **+0.3784, p′₂ = 0.2121**
  (AUC test 0.5981; bits CI [+0.286, +0.472]). Subset value was
  +0.389 bits / p′ 0.1860.
- In-sample structure oracle (Table-5 analogue): AUC 0.6951,
  bits = **+1.0234, p′ = 0.1468** (bits CI [+0.900, +1.149]).
  Subset value was +1.597 bits / p′ 0.0900.
- Holdout oracle arms: structure-only +0.4091 bits (p′ 0.2085);
  structure+target +0.9293 bits (p′ 0.1552).
- Best single descriptor sweep: TPSA, bits +0.6067 (p′ 0.1868, AUC
  0.6189); all 12 descriptor sweeps are in `results/table5_p2.json`.
- Canonical rules (Table-6 analogue) all remain negative-bits on the
  full panel: lipinski_ro5 −0.1376 (p′ 0.2779), mw_le500 −0.1594
  (p′ 0.2809), qed_ge05 −0.0729 (p′ 0.2690), veber −0.1322 (p′ 0.2772),
  leadlike −0.0558 (p′ 0.2667).

Every rescue ceiling was regenerated by the Lemma-1 identity on the
structure basis (p = 0.259178); all identity checks PASS
(`results/join_checks_p2_completed.json`).

## 4. Kill-criteria outcomes

- **K1** checksum mismatch — did not fire. SHA-256 verified OK against
  the release's official `checksums.txt`.
- **K2** descriptor reproduction failure — did not fire. 10,116/10,116
  cells match at printed precision; max abs diff 1.14e-13 (round-trip
  noise only).
- **K3** completed-basis post-edge resolution < 50% — did not fire:
  resolution is 0.9976.
- **K4** payment / paid model required — did not fire. $0 spent; the
  only source was the free public EBI FTP release.
- **K5** chemreps unreachable — did not fire. The file was reachable;
  the transfer was slow (~3.6 MB/min, two server-side cuts and one
  runtime restart) and completed via a logged resume loop, with the
  checksum as the integrity arbiter.

## 5. Process notes (for the record)

- The first K2 script draft used an exact-equality pass bar; the
  deposited CSV's float round-trip made that bar wrong relative to the
  design record's actual words ("match at the pipeline's printed
  precision"). The script was corrected to the record's criterion (6-dp
  printed precision) with exact-equality statistics still reported in
  full in the log — the underlying numbers did not change.
- 51 of 44,208 missing molecule IDs have no canonical SMILES in the
  ChEMBL 36 chemreps file; together with molecules on edges they leave
  26 post edges and 25 pre edges unresolved. Nothing was fetched from
  any other source for them.

## 6. Independent validation (§2.7 of the design record)

`code/validate_completion.py` — fresh code, no pipeline imports —
re-derived from raw counts: both resolution rates, p₂, B₂(0.0882), all
12 descriptor sweeps (fresh sweep implementation), the oracle sweep on
the deposited scores, the five canonical rules, both holdout arms
(honest cut re-derived by a fresh frozen sweep on the deposited train
scores, applied to the deposited test scores), and every structure
rescue ceiling by the Lemma-1 identity. **15/15 checks PASS; OVERALL
PASS** (`logs/validate_completion.log`, exit 0).

## 7. Join rule verdict (design record §3, adopted from the 2026-12-05 freeze §4)

1. Non-degeneracy — PASS on record (2026-12-05), unchanged.
2. Headline ceilings carry on Panel 2, structure family:
   - **(i) Best honest arm p′₂ < p₂: YES.** Structure+target holdout
     honest p′₂ = **0.1606** < p₂ = **0.259018** (bits +0.8702 > 0).
   - **(ii) Every arm's p′₂ > 0.0882: YES for every structure arm.**
     The smallest achieved p′ among positive-bits structure arms is the
     in-sample oracle's **0.1468**; no structure arm's bits reach
     B₂(0.0882) = 1.8535 (largest is the oracle's 1.0234). The audit's
     central verdict therefore replicates in form on the completed
     structure basis.
   - **Scope note (honesty rider):** condition (ii) does **not** hold
     across both families — the relational arm mol_seen, standing from
     2026-12-05 and not re-run, has p′ = 0.0841 < 0.0882 (bits +1.928 ≥
     B₂). That panel-dependence of the relational family is exactly
     what the design record's honesty rider requires be reported
     verbatim alongside any join; the headline-ceilings claim may be
     described as anchored on two panels only for the structure family.
3. Independent validation OVERALL PASS — on file (§6).

**Verdict: the join rule's three conditions are met for the structure
family on the completed basis.** Per the tasking, no manuscript edit
was made; the join itself (new subsection + table in §9, §11 caveat 1
extension) is the owner's next step, carrying both families' Panel-2
results verbatim per the honesty rider.

## 8. File inventory (SHA-256; full MD5 inventory in `logs/file_inventory_md5.txt`)

Data:
- `data/smiles_p2_missing.csv` — 44,157 extracted SMILES —
  `4e60a4032f5d1ccb59ff0733d1ddadbc6d48e66ded37f50bdd3750072c772a7a`
- `data/smiles_p2_all.csv` — completed 45,000-molecule SMILES set
- `data/descriptors_p2.csv` — 45,000 × 12 descriptors —
  `bd7121627b00cc3ca400f1ddeae5d76374f7a28618452510644446a8a9ff9f74`
- `data/panel2_molecule_sets.json` — set accounting (45,051 / 843 / 44,208 / 44,157 / 51)
- `data/scores_oracle_p2.csv.gz`, `data/scores_holdout_p2_struct.csv.gz`,
  `data/scores_holdout_p2_struct_tgt.csv.gz` — deposited model scores

Results:
- `results/table5_p2.json` (descriptor sweeps + oracle) —
  `691e97d872f9aac3d9a3d7c378a54708a408d7dbb9adf64e1fca2d10c5a1fbcb`
- `results/table6_p2.json` (canonical rules) —
  `43a31185b372a8c8ee748a03a6034975164eb47b5ae394bb88a84115f38b8e8b`
- `results/table7_p2.json` (holdout arms) —
  `0940da5d5a84c8cf19c826b72c4d6926c836abfb080822eb5aaa6b4121b79a1e`
- `results/table8_p2_structure.json` (Wilson intervals) —
  `32eb2c53c3aef7ee78a3686deb8f41c6e1d32db59e5a943ba2887317baa9862e`
- `results/bootstrap_p2_structure.json` (cluster bootstrap) —
  `0bbdd3e7d3a5fd83cc7e3d286c3cf45f7f3706f908c85af73b66acab0774d0a9`
- `results/bar2.json`, `results/corpus_stats2_completed.json`,
  `results/descriptors_p2_meta.json`,
  `results/join_checks_p2_completed.json` —
  `1eaf1ef8068e52f320ad7200ae7a2ddf5026086bed5d872aa9287063032b528c`

Code: `code/extract_smiles_p2.py`, `code/descriptor_core.py`,
`code/k2_reproduction_check.py`, `code/descriptors_p2.py`,
`code/panel2_structure_completion.py`, `code/panel2_intervals_completion.py`,
`code/validate_completion.py`.
Logs: `logs/` (checksum verification, download resume, extraction, K2
JSON + log, descriptor meta log, both measurement stage logs, validator
log, bulk-deletion note, hash inventories).
Kept download artefacts: `download/checksums.txt` (official release
checksums), `download/chemreps_checksum_line.txt`, `download/resume_loop.sh`.
The bulk `chembl_36_chemreps.txt.gz` was deleted after extraction, per
the design record.
