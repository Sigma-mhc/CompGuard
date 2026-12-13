# CompGuard 1.1.0

- Official submission release (code-identical to audited release candidate `1.0.1.9004`, with updated `DESCRIPTION` author/URL metadata and clean semantic version `1.1.0`).
- Includes all three explicit reference-audit contracts (`source_ref_meta`, `ref_meta`, `reference_manifest`), `comparison`/`strict` policy routing, physical `Other` cell counting, native `camera_gls()`, and 216 passing `testthat` assertions.

# CompGuard 1.0.1.9001 (audit candidate)

- Preserve study contrast tiers, resolve TCGA aliases and validate sample identifiers and GLS contrasts.

# CompGuard 1.0.1.9000 (development candidate)

- Added `summarize_analysis_plan()` to connect executed and skipped models to their estimands, routing reasons and user actions.
- Added `export_compguard_results()` for an HTML report, full tables, RDS, settings, session information and manifest in a new output directory.
- Clarified reference eligibility labels and rule-based defaults while retaining legacy status codes.
- Updated the README and executable vignette for the pan-compartment interface; clarified the sample-tail abundance rule and BH interpretation.
- Statistical models, abundance thresholds and strategy routing are retained from the audited R5 / 1.0.0 baseline.

- Replaced engine calibration assurances in human-readable output with test-assumption descriptions and an explicit run-specific calibration assessment; legacy object codes are retained.

- Map unique annotation labels once before expanding to reference cells, avoiding repeated regex work on large cell metadata. Explicit custom maps now apply consistently to every occurrence of a label.
# CompGuard 1.0.1.9002 (R5R3 candidate)

- Count observed Other reference cells before interpreting target semantics.
- Keep Other unknown in donor and modality fields. Residual Other targets retain
  a primary-promotion guard; explicit mapping to a defined target is supported.
- Preserve all numerical reference and abundance thresholds. Source-atlas and
  sampled-reference diagnostics must be interpreted at their recorded scope.

# CompGuard 1.0.1.9003 (R5R3 reference-policy candidate)

- Separate optional source-pool metadata from sampled-reference metadata.
- Check explicit sample/donor/reference-fold manifests for overlap and metadata
  integrity. Integrity failures block target execution even in exploratory mode.
- Permit quantity-warning-only sampled references as explicitly labelled
  unverified comparisons when the manifest passes. Never promote these to the
  rule-based primary comparator. Retain all old thresholds, guards and strict mode.
- Export reference-scope audits and the supplied fit manifest with the result.

# CompGuard 1.0.1.9004

- Apply a compartment's abundance GUARD before invoking its target-expression
  fit. Previously the multi-compartment wrapper calculated and then discarded
  that result. Reporting eligibility and numeric abundance thresholds are
  unchanged; the skipped fit now has no shrinkage diagnostic.
- Add a regression that observes target-fit invocations under abundance GUARD.

