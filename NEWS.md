# ninetails 2.0.1 (development)

## Visualisation

* **`plot_nonA_metaplot()`** plots the distribution of non-A residues along
  poly(A) tails, for one residue or all, on one plot or in separate panels.

## Bug fixes

* **`count_nonA_abundance()` now counts reads, not residues.** A read with two
  or more non-As was counted once per residue, which inflated the `two` and
  `more` categories in `plot_nonA_abundance()`. The function also works with
  the default `grouping_factor = NA`, which failed before. Contributed by
  Chen-Yang Su (#24) - Dziękuję!
* `plot_nonA_abundance()` works with the default `grouping_factor = NA`, which
  failed before.


# ninetails 2.0.0 (major release)

## cDNA pipeline: dedicated poly(A) and poly(T) models

The cDNA runs the dedicated double-model pipeline. Each read orientation has its
own model, trained on IVT beta-gal spike-ins with a single C, G, or U in a 60 nt
poly(A) tail. Predictions are reported as residues of the RNA tail. The pipeline
is a new feature and will be improved. Feedback much appreciated.

* **`check_tails_dorado_cDNA()`** accepts Lachesis output (`lachesis`
  argument, recommended). The Dorado route (BAM + summary) is still available.
* Tail signals are no longer winsorised or downsampled, and the whole tail is
  scanned with sliding windows. New functions: `read_tail_coordinates_cdna()`,
  `extract_tail_signals_cdna()`, `normalise_tail_cdna()`,
  `create_tail_windows_cdna()`, `create_gaf_cdna()`, `predict_nonA_cdna()`,
  `call_nonA_cdna()`.
* Calls of each signal part are written to disk, so memory usage does not grow
  with the size of the run.
* Reads failing the Lachesis QC are reported as `unclassified` (`QCF`).
* Added cDNA test data (`inst/extdata/test_data/pod5_cDNA/`) with expected
  outputs, and unit tests for the cDNA functions.

## Bug fixes

* Reverse-strand reads are now reverse-complemented in
  `extract_data_from_bam()`.
* Dorado summaries with `input_filename` or `alignment_mapping_quality` are
  accepted in the DRS and cDNA pipelines (`filter_dorado_summary()`,
  `create_outputs_dorado()`, `extract_data_from_bam()`).

## Documentation

* README and `vignette("detection")` describe the cDNA route, with a scheme of
  the pipeline (`man/figures/cdna_pipeline.png`).
* Added the notebook for DRS training-set preparation,
  `training/prepare_trainingset_drs.Rmd`.

# ninetails 1.0.84 (development)

## cDNA pipeline: training-set production

The cDNA pipeline still runs the DRS model on both read orientations, because no
cDNA training data existed. The Guppy training-set functions cannot produce
them: they read multi-fast5 files and nanopolish tables, and they hardcode the
pseudomove polarity of every residue (G peak, C/U valley), which has not been
established for the DNA chemistry. Two sets are needed, one per orientation,
since polyT reads carry the tail as its complement.

* **`extract_tail_signals_trainingset_cdna()`** filters the Dorado summary with
  `filter_dorado_summary()`, optionally keeps only the contigs of the labelled
  spike-in constructs, extracts basecalled sequences from the BAM, calls the
  orientation with `detect_orientation_single()`, and extracts winsorized,
  downsampled tail signals from POD5 with `extract_tails_from_pod5()`. Signals
  are returned split into `polya_signals` and `polyt_signals`, together with a
  `read_annotation` lookup table (contig, tail type, tail length, signal
  length). No signal reversal is applied; the orientations train separate
  models.
* **`create_tail_feature_list_trainingset_cdna()`** computes pseudomoves with
  `filter_signal_by_threshold_trainingset()` and applies the residue-specific
  retention criterion of the Guppy routine (`nucleotide = "A"` keeps reads
  without a qualifying run, `"C"`/`"G"`/`"U"` keep reads with one). It keeps
  the four-slot per-read layout of `extract_tail_data_trainingset()` (with
  `NA` in the fast5 and moves slots), so `create_tail_chunk_list_trainingset()`,
  `create_tail_chunk_list_A()`, `filter_nonA_chunks_trainingset()`,
  `create_gaf_list()`, and `create_gaf_list_A()` are reused unchanged.
* **`count_pseudomove_runs_trainingset_cdna()`** and
  **`plot_tail_features_trainingset_cdna()`** are the lookups used to establish
  the pseudomove polarity of a labelled dataset before filtering, and to inspect
  single reads.
* **`prepare_trainingset_cdna()`** mirrors `prepare_trainingset()` for one
  nucleotide and one orientation; the polarity is passed explicitly as `value`
  instead of being hardcoded.
* The step-by-step notebook with all lookups lives in
  `training/prepare_trainingset_cdna.Rmd` (excluded from the package build).

## cDNA pipeline: independent validation of orientation calls

The cDNA pipeline classifies each read as `polyA`, `polyT` or `unidentified` by
matching Dorado's SSP and VNP primers against both ends of the basecalled
sequence. That call is made entirely from sequence, so nothing in the pipeline
previously contradicted it when it was wrong.

* **`infer_cdna_layout()`** reads the orientation off the *signal* instead, by
  comparing the sizes of the pre-tail and post-tail regions and taking the larger
  side to be the transcript body. It is deliberately strict — a region below
  `min_region_samples` (default 100), or a larger/smaller ratio below
  `strictness_ratio` (default 1.5), returns `"ambiguous"` rather than committing
  to an orientation.
* **`cdna_layout_agreement_marker()`** pairs the sequence-based call with the
  layout-based one and collapses the result to a single character, so
  disagreements are visible at a glance in a table of thousands of reads.
* **`launch_cdna_signal_browser()`** puts the two side by side. It takes a Dorado
  summary and the output of `detect_orientation_multiple()`, joins them on
  `read_id`, and reports how many reads carried no matching `tail_type` rather
  than silently dropping them.

The two methods are independent by construction — one reads primers, the other
reads region geometry — so agreement is evidence and disagreement is a read worth
looking at.

## Dorado 1.4.0 compatibility

Dorado 1.4.0 renamed the POD5 column in its summary output from `filename` to
`input_filename`. `preprocess_inputs()` and `launch_cdna_signal_browser()` now
accept either spelling, normalising to `filename` internally.

## Bug fixes

* **Read IDs containing underscores are no longer truncated.** Chunk names have
  the form `<read_id>_<chunk_index>`, and the read ID was recovered by splitting
  on `_`, which cut UUID-style identifiers short and orphaned their predictions.
  Only the trailing `_<digits>` is stripped now.
* **`detect_orientation_multiple()` no longer overwrites its input files.** The
  classified table is written to a sibling `<name>_classified.tsv`, leaving the
  original sequence files untouched. Overwriting them risked corrupting user
  input on a partial failure, and made re-runs non-idempotent — the second pass
  would re-classify an already-tagged file.
* **An empty signal vector no longer aborts feature extraction.**
  `filter_signal_by_threshold()` returns no pseudomoves for a zero-length signal
  rather than iterating its z-score loop backwards.
* `split_tail_centered_dorado()` pads chunks that would start before the
  beginning of the signal with random draws from the five most frequent observed
  values, rather than a fixed constant, keeping chunk length at 100 without
  introducing a flat artificial segment for the CNN to learn from.

## Documentation

* The package now has a changelog, rendered on the pkgdown site.
* The pkgdown reference index groups all exported functions by pipeline and role,
  with the Guppy pipeline marked legacy throughout.
* Vignettes covering detection, postprocessing, plotting, signal inspection, the
  Shiny dashboard and tailfindr compatibility.
* License changed from MIT to GPL (>= 3).

---

# ninetails 1.0.78

*Released 2026-05-07.*

Dorado-compatible DRS processing with a Shiny application for signal browsing.

* `launch_signal_browser()` for Dorado DRS (POD5) data and
  `launch_signal_browser_guppy()` for Guppy legacy (fast5) data, with non-A
  modification overlays on the raw signal trace.
* The cDNA pipeline is present but **under construction** and should not be used
  for analysis.

---

# ninetails 1.0.4

*Released 2025-09-28.*

* **Full POD5 and Dorado support.** `check_tails_dorado_DRS()` processes direct
  RNA sequencing data basecalled with Dorado ≥ 1.0.0, reading poly(A) coordinates
  from the Dorado summary rather than Nanopolish.
* **The fast5/Guppy pipeline is preserved as legacy mode** via
  `check_tails_guppy()`, and is no longer actively developed.
* Additional pipelines announced as forthcoming.

---

# ninetails 1.0.3

*Released 2024-12-05.*

* Fixed the export of the tailfindr compatibility function.

---

# ninetails 1.0.2

*Released 2024-04-02.*

* **Compatibility with tailfindr output.** `check_polya_length_filetype()`
  detects whether a poly(A) length file came from Nanopolish or tailfindr and
  converts the latter via `convert_tailfindr_output()`. Only DRS data are
  accepted; tailfindr cDNA output is rejected explicitly.

The `v.1.0.2_manuscript` tag (2024-08-13) marks the version accompanying the
manuscript.

---

# ninetails 1.0.0

*Released 2023-11-23.*

* First stable release. Features added, code optimised, typos fixed.

---

# ninetails 0.9.0

*Released 2023-10-03.*

* Performance fixes.

---

# ninetails 0.7.0

*Released 2023-01-18.*

* Performance fixes.
* Fixed potential issues arising from input file incompatibility.
* Clarified comments and descriptions throughout.

---

# ninetails 0.4.1

*Released 2022-10-13.*

* Added statistical functions, data visualisation, and postprocessing features.
* Fixed a bug that diverted `stdout`.

---

# ninetails 0.4.0

*Tagged 2022; no accompanying release notes.*

---

# ninetails 0.3.1

*Released 2022-09-02.*

* Windows compatibility.

---

# ninetails 0.3.0

*Released 2022-08-23.*

* Fixed R dependency issues.
* Fixed the Nanopolish input argument.

---

# ninetails 0.2.0

*Released 2022-08-23.*

* Prerelease with major updates.

