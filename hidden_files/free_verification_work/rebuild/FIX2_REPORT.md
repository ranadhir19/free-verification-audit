# FIX2 REPORT — Free Verification rebuilt manuscript (post-tester pass)

**Date:** 2026-10-30. **Scope:** exactly two fixes from `tester_report.md`
(M1 mandatory, O1 optional) applied to
`files/Free_Verification_rebuilt.tex`; recompiled
`files/Free_Verification_rebuilt.pdf` via latex-on-http (article class).
No other section changed; no number other than the O1 label changed;
`validate.py` was **not** modified. No submission, no GitHub push.

## M1 — Abstract trimmed to the journal's 250-word hard limit

- Word count (pdftotext extraction of the rendered abstract, whitespace
  split, "Abstract"–"Keywords" span — the tester's own method):
  **298 → 245 words** (target band 240–248; limit 250).
- Compression was prose-only. Every printed number is unchanged:
  23,710 post-cutoff hypotheses; 17,143 genuine / 6,567 spurious;
  p = 0.2770; AUCs 0.4929–0.4954 and 0.7266; +0.729 oracle; 1.206
  holdout; requirement 1.85 bits (loop model) / 1.99 bits (static);
  "four of the five" with Veber indistinguishable from zero (not
  decisively harmful). Headline verdict unchanged ("under half the
  bar"; "the canonical knowledge fails it").

## O1 — Tractability figure corrected to the ≥0.5 definition (+0.857)

The value +0.864 is the ≥0.7 cut; under the paper's own definition
(pre-cutoff hit-rate ≥ 0.5) tractability earns +0.857. Two sentences
changed:

1. **Abstract.** Old: "…and its tractability filter earns $+0.864$ bits
   --- still less than half the bar." New (within the M1 rewrite):
   "…a target's pre-cutoff hit-rate is informative (AUC $0.7266$), its
   tractability filter earning $+0.857$ bits --- under half the bar."
2. **§1, Contribution 2.** Old: "and target tractability $+0.864$;"
   New: "and target tractability $+0.857$;"

§9 and the tables were not altered: the remaining +0.864 occurrences
are the Table 4 ≥0.7 row, §9.1 ("worth $+0.864$ bits at the 0.7 cut"),
and the §9.5 interval-table ≥0.7 row — all explicitly cut-labelled.

## Validation

- `rebuild/validate.py` re-run from the actual tree:
  **OVERALL PASS, exit 0, 125 checks PASS, 0 FAIL**
  (log: `results/validate_run_fix2.log`).
- Note on process: the validator's Stage C "tex abstract counts" anchor
  is phrasing-sensitive (it matches the literal span "…measured error
  rate $p = …$" on one line). The first trimmed draft failed that one
  check on phrasing alone (all numbers correct). The fix was made on the
  manuscript side — the word "measured" restored and the parenthetical
  kept on one line — leaving the validator and the check exactly as
  frozen. Final run passes with the check at full strength.

## Final artifacts

- `files/Free_Verification_rebuilt.pdf` — **15 pages** (unchanged),
  **300,376 B**, compiled from the fixed .tex (HTTP 201, pdfTeX).
- Abstract extracted from the final PDF: **245 words**; +0.857 present,
  0.864 absent from the abstract; +0.864 retained in §9/Table 4 at the
  0.7 cut.
- Stale OLD-run value sweep of the .tex (19,645; 15,564; 12,494; 3,070;
  0.1973; 1.345; 1.267; 0.5643, in both plain and `19{,}645`-style
  forms): **zero hits**.

**Status: STOPPED before submission, per instructions.**
