# Package index

## Combine sketches

Read a project’s sourmash signatures into one table, keeping every hash,
and join sample metadata: isolate or metagenome, species and source.

- [`smash_aggregate()`](https://bjklab.github.io/smash2lab/reference/smash_aggregate.md)
  : Combine sourmash signatures and join sample metadata
- [`smash_hashes()`](https://bjklab.github.io/smash2lab/reference/smash_hashes.md)
  : One row per sketch and hash

## Plot the cohort

See how the cohort was sampled: one row per subject, one point per
sample, coloured by source or isolate species.

- [`smash_timeline()`](https://bjklab.github.io/smash2lab/reference/smash_timeline.md)
  : Plot a cohort's sampling timeline

## Plot hashes

A hashes x samples heatmap across subjects, sources and time.

- [`smash_heatmap()`](https://bjklab.github.io/smash2lab/reference/smash_heatmap.md)
  : Plot a heatmap of hashes across subjects, sources and time

## Compare sketches

Compare every pair of sketches in R, with the similarities of sourmash
compare, or read that command’s output; and plot the comparisons as a
matrix, distribution, ordination or network.

- [`smash_compare()`](https://bjklab.github.io/smash2lab/reference/smash_compare.md)
  : Compare sourmash sketches in R

- [`smash_compare_matrix()`](https://bjklab.github.io/smash2lab/reference/smash_compare_matrix.md)
  : A samples x samples matrix of similarities

- [`smash_read_compare()`](https://bjklab.github.io/smash2lab/reference/smash_read_compare.md)
  :

  Read the output of `sourmash compare`

- [`smash_compare_plot()`](https://bjklab.github.io/smash2lab/reference/smash_compare_plot.md)
  : Plot pairwise comparisons of sketches

## Example data

sourmash signatures and run metadata from BioProject PRJNA1556220,
installed with the package.

- [`smash_example()`](https://bjklab.github.io/smash2lab/reference/smash_example.md)
  : Paths to the example data installed with smash2lab

## Package

- [`smash2lab`](https://bjklab.github.io/smash2lab/reference/smash2lab-package.md)
  [`smash2lab-package`](https://bjklab.github.io/smash2lab/reference/smash2lab-package.md)
  : smash2lab: aggregate, compare and visualize sourmash sketches
