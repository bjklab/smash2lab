# smash2lab: aggregate, compare and visualize sourmash sketches

smash2lab picks up where the sourmash functions of
[sra2lab](https://github.com/bjklab/sra2lab) (`smash_runs()`,
`smash_stream()`, `smash_local()`) leave off. Its core functions are:

- [`smash_aggregate()`](https://bjklab.github.io/smash2lab/reference/smash_aggregate.md):

  read and combine the signature files, keeping every hash, and join
  sample metadata (such as the run table from
  [`sra2lab::get_bioproject_runs()`](https://bjklab.github.io/sra2lab/reference/get_bioproject_runs.html)),
  recording whether each sample is a cultured isolate (with its species)
  or a metagenome, and its source.
  [`smash_hashes()`](https://bjklab.github.io/smash2lab/reference/smash_hashes.md)
  gives one row per hash.

- [`smash_timeline()`](https://bjklab.github.io/smash2lab/reference/smash_timeline.md):

  plot the cohort's sampling timeline: one row per subject, one point
  per sample, coloured by sample source or by isolate species.

- [`smash_heatmap()`](https://bjklab.github.io/smash2lab/reference/smash_heatmap.md):

  plot hashes (rows) across subjects, sample sources and time (columns).

- [`smash_compare()`](https://bjklab.github.io/smash2lab/reference/smash_compare.md)
  and
  [`smash_compare_plot()`](https://bjklab.github.io/smash2lab/reference/smash_compare_plot.md):

  compare every pair of sketches in R, with the similarities of
  `sourmash compare`, and plot them as a matrix, a distribution, an
  ordination or a network.
  [`smash_read_compare()`](https://bjklab.github.io/smash2lab/reference/smash_read_compare.md)
  reads `sourmash compare` output instead.

## Details

Example sourmash signatures of 18 SRA runs from BioProject PRJNA1556220
and the BioProject's run table are installed with the package; see
[`smash_example()`](https://bjklab.github.io/smash2lab/reference/smash_example.md).

## See also

Useful links:

- <https://bjklab.github.io/smash2lab/>

- <https://github.com/bjklab/smash2lab>

- Report bugs at <https://github.com/bjklab/smash2lab/issues>

## Author

**Maintainer**: Brendan J. Kelly <brendank@upenn.edu>

Authors:

- Brendan J. Kelly <brendank@upenn.edu>
