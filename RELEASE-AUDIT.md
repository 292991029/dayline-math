# Release verification — 2026-12-27

## Snapshot identity

- Six source bundles from the 2026-12-26 current-paper collection: six active paper manuscripts and one frozen bilingual technical note.
- All six ZIP files opened without CRC errors; all supplied SHA-256 manifest entries matched before and after computational checks.
- All 18 main/supplement PDFs in the bundles matched the corresponding Drive copies by MD5 and file size. The three additional generated figures are part of their source packages.
- Compared text of 14 editable bilingual manuscript documents with extracted PDF text and checked formula-heavy low-matching passages against TeX. No substantive textual drift was identified by this check; it is not an exact document or mathematical-equivalence proof. Typesetting source is authoritative for formulae and the repository releases a dated source/PDF snapshot, not a live document.
- Earlier review versions and a separate PDF-only OHLC predecessor are not included in this release.

## Reproduction performed

| Package | Checks run | Result |
|---|---|---|
| Projection mixability | Integrity, six exact/bilingual routines, full SciPy numerical diagnostics | Passed. Recomputed CSV identical; some floating-point JSON differences under a different numerical environment, max observed absolute difference ≈ 6.37e-12; numerical assertions passed. |
| Portfolio drawdown A and B | Full A including 98,639 prefiltered small-grid cases; B geometry, greedy and 320 derived incidence cases; bilingual formulas, tables and references | Passed. Original market archive was not present or redistributed; price-to-incidence reconstruction was not run. |
| Borda committee turnover | Opening examples, source consistency, boundary and orbit checks, printed-ballot recount, finite partial-turnover checks and 35 independent positional-solver comparisons | Passed for these selected checks (16 infeasible and 19 feasible, no inconclusive responses). The optional larger exhaustive runs were not rerun; do not infer general proof from these checks. |
| Borda extreme spoilers | Six README offline verification routines including independent three-nine certificates | Passed. |
| Call auctions | Full six offline suites | Passed; examples synthetic, not actual execution data. |
| Fleet/contract attribution | Full offline checks, local source-link and matching verification | Passed for frozen technical-note scope; public report links were not independently reauthenticated. |

## Limits and review status

A fresh TeX rebuild was attempted with Tectonic in offline mode; the environment lacked its cached LaTeX format resources. Original PDFs are retained and verified against the corresponding source package manifests. No claim of a fresh compilation is made. No proof of novelty or comprehensive independent line-by-line proof validation is asserted. Manuscript working status and attribution remain subject to author review before journal submission.

The release excludes raw prices, security identifiers, date crosswalks, private credentials, former internal audit notes and earlier revision packages. A scan of textual software/source files found no obvious credential strings. No blanket license covers third-party input data, linked publications or dependencies. See LICENSE.md.

