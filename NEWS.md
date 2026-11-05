## Changes in version 0.99.12 (2026-11-05)

* `markGenesSide` is now honoured for `plotType = "heatmap"` in
  `visCluster()`: setting it to `"left"` moves the `markGenes` labels to the
  left of the heatmap instead of only flipping the label text (issue #172).
* Clarify in the docs that `markGenes` draws labels outside the heatmap body
  via `ComplexHeatmap::anno_mark()`, and that `showRowNames = TRUE` is the way
  to print row names on the heatmap itself.

## Changes in version 0.99.11 (2026-11-05)

* Fix `plot_pseudotime_heatmap2()` and `plot_genes_branched_heatmap2()` failing
  with `object 'sm.ns' not found` followed by
  `missing value where TRUE/FALSE needed` when VGAM was not attached
  (issue #174). VGAM is now attached temporarily for the smoothing step, so
  `library(VGAM)` is no longer required.
* Raise a clear error when curve fitting returns an all-NA matrix instead of
  letting `pheatmap` fail later with an opaque message.

## Changes in version 0.99.10 (2026-11-05)

* Fix `visCluster()` failing with `'x' and 'units' must have length > 0` when
  some clusters have no enriched GO/KEGG terms (issue #175, thanks @Yin-Tuo).
  Clusters without terms are now skipped in textbox and bar annotations, and
  `baranno` / `baranno.kegg` are always initialised.
* New arguments `termAnnoWidth` and `keggAnnoWidth` control the maximum width of
  the GO/KEGG term text boxes (`grid::unit()`), so long terms wrap automatically.

## Changes in version 0.99.0 (2025-08-01)

Submitted to Bioconductor
