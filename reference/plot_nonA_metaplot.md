# Metaplot of non-A residue positions along the poly(A) tail

Plots aggregated positions of non-A residues within poly(A) tails. In
other words, pooled over all reads. Positions are binned and for each
residue (and grouping variable, if provided), the fraction of its
occurrences within each bin is represented as a line. The fractions of a
given residue sum to 1, so the plot shows the positional distribution of
non-As, not how frequent they actually are.

## Usage

``` r
plot_nonA_metaplot(
  residue_data,
  grouping_factor = NA,
  position = "relative",
  base = "all",
  facet = FALSE
)
```

## Arguments

- residue_data:

  Data frame or tibble containing non-A residue predictions from the
  ninetails pipeline. Must contain the columns `prediction`,
  `est_nonA_pos` and `polya_length`.

- grouping_factor:

  Character string (default `NA`). Name of a column to use as a grouping
  variable (e.g. `"sample_name"`). Each group is drawn in a separate
  facet.

- position:

  Character string (default `"relative"`). Defines the x axis; one of
  `"relative"`, `"3prime"` or `"5prime"`. See the Position Modes
  section.

- base:

  Character string (default `"all"`). Residue to plot; one of `"C"`,
  `"G"`, `"U"` or `"all"`.

- facet:

  Logical (default `FALSE`). If `TRUE`, each residue is drawn in a
  separate panel. Combined with `grouping_factor` it gives a grid with
  groups in rows and residues in columns.

## Value

A ggplot2 object.

## Details

Position of each residue is inferred from `est_nonA_pos` (distance from
the 3' end of the tail, in nucleotides) and `polya_length`. Rows with
missing values, a non-positive tail length, a position outside of the
tail or a prediction other than C, G or U are dropped with a warning.

Position reporting modes:

- `"relative"`:

  Each tail is scaled to the 0-1 range (0 = 5' end, 1 = 3' end) and
  split into 20 equal bins, so tails of different lengths can be
  overlaid. A residue lying exactly on a bin edge is counted half in
  each of the two neighbouring bins.

- `"3prime"`:

  Distance from the 3' end of the tail in nucleotides, binned every 5
  nt.

- `"5prime"`:

  Distance from the 5' end of the tail (transcript body) in nucleotides,
  binned every 5 nt.

## See also

[`plot_rug_density`](https://LRB-IIMCB.github.io/ninetails/reference/plot_rug_density.md)
for per-residue scatterplots,
[`plot_panel_characteristics`](https://LRB-IIMCB.github.io/ninetails/reference/plot_panel_characteristics.md)
for the summary panel,
[`read_residue_single`](https://LRB-IIMCB.github.io/ninetails/reference/read_residue_single.md)
for loading residue data.

## Examples

``` r
if (FALSE) { # \dontrun{

plt <- ninetails::plot_nonA_metaplot(
  residue_data = residue_data,
  grouping_factor = "sample_name",
  position = "relative")
print(plt)

} # }
```
