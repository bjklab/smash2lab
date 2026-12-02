# Following hashes across subjects, sources and time

Each hash in a sketch stands for one k-mer of the sequence sketched. At
k = 31 a k-mer is, almost always, specific to one species, and at k = 51
to one strain or a few closely related ones, so a hash seen again in a
subject’s later samples, or in another subject’s, marks DNA that
persisted or was shared.
[`smash_heatmap()`](https://bjklab.github.io/smash2lab/reference/smash_heatmap.md)
draws a hashes x samples heatmap: one row per hash, one column per
sample, with the columns split by subject, ordered by time and labelled
by source.

## Files you need

smash2lab works on files you already have: sourmash signatures (usually
made with [sra2lab](https://github.com/bjklab/sra2lab)) and the samples’
metadata. Unlike taxonomic or functional profiles, sketches need no
reference database to read, combine or compare. A typical analysis
directory looks like this:

    ~/projects/
    └── PRJNA1556220/                        <- analysis directory (working directory)
        └── data/
            ├── PRJNA1556220_runs.csv        <- run metadata
            └── smash/                       <- one .sig per run and sketch setting
                ├── SRR41520862_k31_scale1000_seed42_abund.sig
                ├── SRR41520862_k51_scale1000_seed42_abund.sig
                └── ...

**The signatures** come from
[`sra2lab::smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.html),
`smash_stream()`, `smash_local()` or `multiprocess_runs()`, which run
`sourmash sketch dna` in sra2lab’s `smash_env` conda environment (made
by
[`sra2lab::setup_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/setup_conda.html)).
They write one `<id>_k<k>_scale<scaled>_seed<seed>_<method>.sig` per
sample and setting:

``` r

runs <- sra2lab::get_bioproject_runs("PRJNA1556220")
write.csv(runs, "data/PRJNA1556220_runs.csv", row.names = FALSE)

# k = 31 for species-level comparisons, k = 51 for strains
sra2lab::smash_runs(runs, k = c(31, 51), scaled = 1000, method = "abund")
```

Any other sourmash signature files work too (`.sig`, `.sig.gz` or `.zip`
collections, e.g. from `sourmash sketch` run by hand), as long as they
hold FracMinHash (`scaled`) sketches. smash2lab reads them in R;
sourmash is needed only to make them, and optionally to compare them
(see
[`vignette("smash-compare")`](https://bjklab.github.io/smash2lab/articles/smash-compare.md)).

**Run metadata: isolates and metagenomes.**
[`sra2lab::get_bioproject_runs()`](https://bjklab.github.io/sra2lab/reference/get_bioproject_runs.html)
returns one row per SRA run, with the BioSample attributes the
submitters gave. Its columns depend on the BioSample package the
BioProject used, the two packages that
[lv2sra](https://github.com/bjklab/lv2sra) prepares submissions for:

| BioSample package | `BioSampleModel` | What was sequenced | Key attributes |
|----|----|----|----|
| Metagenome or environmental | `Metagenome or environmental` | a specimen’s whole microbial community | `organism` (a metagenome type, e.g. “human gut metagenome”), `isolation_source`, `host_subject_id`, `collection_date` |
| Microbe | `Microbe` | a cultured isolate | `organism` (the isolate’s species, e.g. “Klebsiella pneumoniae”), `isolate` or `strain`, `isolation_source` (the specimen it was cultured from), `host_subject_id`, `collection_date` |

[`smash_aggregate()`](https://bjklab.github.io/smash2lab/reference/smash_aggregate.md)
uses these to record, for every sketch, whether it is of an isolate or a
metagenome, its source, and for an isolate its species. For local reads
sketched with
[`sra2lab::smash_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.html),
use your own specimen table instead, with one row per specimen ID.

### The example data

smash2lab ships sourmash signatures of 18 runs from BioProject
[PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220),
“Microbiome changes in the peri-heart transplant setting”: skin, stool
and perirectal swab metagenomes from 7 subjects, five of whom have two
to six samples. They are the same runs as the example data of
[sylph2lab](https://github.com/bjklab/sylph2lab),
[funprofiler2lab](https://github.com/bjklab/funprofiler2lab) and
[rgi2lab](https://github.com/bjklab/rgi2lab). The runs were sketched
with
[`sra2lab::smash_stream()`](https://bjklab.github.io/sra2lab/reference/smash_stream.html)
at k = 31 and k = 51 (scaled = 1000, seed = 42, with abundances). To
keep the package small, the shipped sketches keep only k-mers seen at
least twice and are downsampled to scaled = 10000; that is, they are
what `smash_aggregate(min_abundance = 2, downsample = 10000)` would make
of the originals, and are named for their parameters (e.g.
`SRR41520862_k31_scale10000_seed42_abund.sig.gz`). The package also
ships the run table for all 67 runs of the BioProject.
[`smash_example()`](https://bjklab.github.io/smash2lab/reference/smash_example.md)
gives their paths, which stand in for `data/smash` and
`data/PRJNA1556220_runs.csv` below.

The example BioProject holds metagenomes only; the examples for isolates
use small made-up tables, and are marked as such.

## The sketches

Combine the k = 51 sketches with the run table, as in
[`vignette("smash-aggregate")`](https://bjklab.github.io/smash2lab/articles/smash-aggregate.md):

``` r

library(smash2lab)

sketches <- smash_aggregate(smash_example("signatures"),
                            metadata = smash_example("runs"), k = 51)
sketches[, c("sample_id", "host_subject_id", "collection_date",
             "sample_source", "n_hashes")]
#> # A tibble: 18 × 5
#>    sample_id   host_subject_id collection_date sample_source   n_hashes
#>    <chr>       <chr>           <date>          <chr>              <int>
#>  1 SRR41520862 GOL_019         2026-04-16      Stool Swab         14045
#>  2 SRR41520863 GOL_017         2026-04-03      Stool Swab          9248
#>  3 SRR41520865 GOL_017         2026-03-24      Perirectal Swab    12301
#>  4 SRR41520867 GOL_015         2026-05-12      Stool Swab         13111
#>  5 SRR41520868 GOL_019         2026-05-09      Stool Swab         11214
#>  6 SRR41520869 GOL_016         2026-04-09      Perirectal Swab    11235
#>  7 SRR41520870 GOL_016         2026-04-03      Perirectal Swab     4020
#>  8 SRR41520873 GOL_017         2026-03-24      Groin Swab          1687
#>  9 SRR41520874 GOL_034         2026-08-18      Groin Swab          1440
#> 10 SRR41520876 GOL_015         2026-05-17      Stool Swab         14266
#> 11 SRR41520878 GOL_017         2026-04-03      Perirectal Swab     6659
#> 12 SRR41520879 GOL_017         2026-03-27      Stool Swab          9816
#> 13 SRR41520882 GOL_017         2026-03-27      Perirectal Swab     8268
#> 14 SRR41520884 GOL_003         2025-09-16      Stool Swab          2821
#> 15 SRR41520894 GOL_018         2026-03-02      Stool Swab          2410
#> 16 SRR41520897 GOL_015         2026-05-11      Axilla Swab         1383
#> 17 SRR41520902 GOL_003         2025-09-09      Stool Swab         22544
#> 18 SRR41520919 GOL_016         2026-03-30      Axilla Swab         2017
```

## Shared hashes

By default,
[`smash_heatmap()`](https://bjklab.github.io/smash2lab/reference/smash_heatmap.md)
shows the `top_n` (50) hashes found in the most samples, among those in
at least two samples but not in all of them: the hashes that tell
samples apart. Name the subject, time and source columns to lay out the
samples:

``` r

smash_heatmap(sketches, subject = "host_subject_id",
              time = "collection_date", site = "sample_source")
```

![Heatmap of 50 shared k = 51 hashes (rows) across 18 samples (columns)
in panels by subject; a tile marks a hash present in a
sample.](smash-heatmap_files/figure-html/shared-1.png)

Hashes are ordered by clustering (`cluster = "hashes"`), so hashes found
in the same samples sit together. Columns are labelled with the date and
the source of each sample; give `sample_label` to label them otherwise.

`select` changes how the hashes are chosen: `"prevalent"` ranks all
hashes by the number of samples they are in (including those in every
sample), and `"abundant"` by their mean k-mer count. `value` shows k-mer
counts instead of presence; `"log10"` keeps the scale readable:

``` r

smash_heatmap(sketches, subject = "host_subject_id",
              time = "collection_date", site = "sample_source",
              select = "abundant", value = "log10")
```

![Heatmap of the 50 most abundant k = 51 hashes, with tiles coloured by
log10 k-mer count.](smash-heatmap_files/figure-html/abundant-1.png)

## The hashes of a reference sample

`reference` shows the hashes of one or more samples, ranked by the
number of *other* samples they are in. With an isolate as the reference,
the heatmap shows which metagenomes hold its k-mers; here, with a stool
swab of GOL_017 (a subject sampled on three days), it shows which of
that sample’s k-mers turn up in the subject’s other samples, and in
other subjects:

``` r

ref <- sketches$sample_id[sketches$host_subject_id == "GOL_017" &
                            sketches$sample_source == "Stool Swab"][1]
ref
#> [1] "SRR41520863"

smash_heatmap(sketches, subject = "host_subject_id",
              time = "collection_date", site = "sample_source",
              reference = ref, top_n = 40)
```

![Heatmap of 40 k = 51 hashes from one of GOL_017's samples, showing
which other samples contain
them.](smash-heatmap_files/figure-html/reference-1.png)

Ranked this way, the top hashes are those of the reference found in the
most other samples: here each is in 10 to 15 of the other 17, mostly
stool and perirectal swabs of several subjects, so they are k-mers of
organisms common in the gut rather than of this subject’s own strains.
To follow hashes particular to a subject, or to an isolate, choose them
yourself.

## Hashes you choose

For the questions a study asks, choose the hashes yourself. `hashes`
takes a vector of hashes, or a data frame with a `hash` column and a
`group` column that splits the rows into panels. Typically the groups
come from reference genomes or isolates: the hashes of each isolate’s
genome (a species at k = 31, a strain at k = 51). As an example, take
the hashes
[`smash_hashes()`](https://bjklab.github.io/smash2lab/reference/smash_hashes.md)
finds in each of two subjects’ samples and in no other subject’s:

``` r

long <- smash_hashes(sketches, keep = "host_subject_id")
subjects_per_hash <- tapply(long$host_subject_id, long$hash,
                            function(x) length(unique(x)))
private <- long[long$hash %in% names(subjects_per_hash)[subjects_per_hash == 1] &
                  long$host_subject_id %in% c("GOL_017", "GOL_019"), ]

# hashes seen in more than one of the subject's samples, 15 per subject
per_sample <- table(private$hash)
private <- private[private$hash %in% names(per_sample)[per_sample > 1], ]
chosen <- do.call(rbind, lapply(split(private, private$host_subject_id),
  function(d) head(unique(d[, c("hash", "host_subject_id")]), 15)))
chosen <- data.frame(hash = chosen$hash,
                     group = paste("Private to", chosen$host_subject_id))
head(chosen)
#>            hash              group
#> 1  142824986151 Private to GOL_017
#> 2  440409159497 Private to GOL_017
#> 3 1493765244221 Private to GOL_017
#> 4 2549383859309 Private to GOL_017
#> 5 2803473208763 Private to GOL_017
#> 6 3065866222979 Private to GOL_017
```

``` r

smash_heatmap(sketches, subject = "host_subject_id",
              time = "collection_date", site = "sample_source",
              hashes = chosen, show_hash_labels = FALSE)
```

![Heatmap of hashes private to GOL_017 or GOL_019, in two row panels,
across all samples.](smash-heatmap_files/figure-html/chosen-1.png)

These hashes were chosen to be in more than one of the subject’s samples
and in no other subject’s; the heatmap shows which samples, and so how
long, and at which sites, the subject’s own DNA (at the resolution of
51-mers) persisted. GOL_017 has thousands of such hashes, some in five
or all six of the subject’s samples, across stool and perirectal swabs
and ten days. In a transmission study, the same plot of an isolate’s
strain-level hashes across patients and environmental samples, in time
order, shows where that strain was found, and when.

## Options

- `min_abundance` drops hashes seen fewer times than this in sketches
  with abundances, before choosing them (see
  [`vignette("smash-aggregate")`](https://bjklab.github.io/smash2lab/articles/smash-aggregate.md)
  on sequencing errors).
- `cluster = "none"` keeps hashes in rank order; `"samples"` or `"both"`
  also clusters the samples within each subject.
- `top_n = Inf` shows every chosen hash, which can be slow to draw.
- `palette` takes any viridis option.

The result is a ggplot, with the plotted values in its `data` element,
so it can be changed with `+` and saved with `ggsave()`:

``` r

p <- smash_heatmap(sketches, subject = "host_subject_id",
                   time = "collection_date", site = "sample_source")
head(p$data)
ggplot2::ggsave("figs/hash_heatmap_k51.pdf", p, width = 10, height = 7)
```

To compare whole sketches, rather than single hashes, see
[`vignette("smash-compare")`](https://bjklab.github.io/smash2lab/articles/smash-compare.md).
