# TCellBoundary 0.4.0

* Add optional global and depth-adaptive calibration with the same edge ranking.
* Report panel coverage on RNA predictions and reject invalid panel counts.
* Document how the eight-neighbor search interacts with the radius.

# TCellBoundary 0.3.0

* Bundle the complete frozen dual-branch RNA prior model for raw-count inference in pure R.
* Add RCTD full-mode, Seurat and SpatialExperiment adapters.
* Add selective weak-edge reranking, within-section RNA-anchor calibration and optional
  conditional T-cell subtype allocation.
* Add an executable example dataset and an introductory HTML vignette.

# TCellBoundary 0.2.1

* Align section IDs by barcode when generating bundled RNA estimates. Accept
  `coords$core_id` as the default section identifier throughout the matrix
  workflow.
* Match pan-T symbols case-insensitively when raw counts accompany precomputed
  RNA estimates.
* Read Seurat Visium axis names and barcode fields explicitly.
* Clarify the precomputed RNA inputs used for the benchmark, the standalone
  R inference route and the original GitHub RCTD wrapper.

# TCellBoundary 0.2.0

* Bundle frozen RNA estimates, add Seurat and SpatialExperiment adapters, and
  add boundary visualization.

# TCellBoundary 0.1.0

* Initial release of `TCellBoundary` implementing selective weak-edge reranking (`refine_selective_boundaries()`), within-section dual-anchor logit-intercept calibration (`calibrate_lineage_prior()`), conditional fine-subtype allocation (`split_boundary_subtypes()`), and direct `spacexr` RCTD full-mode support (`refine_rctd_selective_boundaries()`).
