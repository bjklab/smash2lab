# Comparing sketches across subjects, sources and time

The point of a sketch is comparison. Two sketches that share most of
their hashes come from similar sequence: at k = 31, genomes of the same
species, or similar communities; at k = 51, the same strain. Comparing
every pair of samples in a study, and asking which pairs are more alike
than expected, is how sketches point to persistence within a subject and
to transmission between subjects.

`sourmash compare` does this from the command line. smash2lab does it in
R:
[`smash_compare()`](https://bjklab.github.io/smash2lab/reference/smash_compare.md)
computes the same similarities from the hashes that
[`smash_aggregate()`](https://bjklab.github.io/smash2lab/reference/smash_aggregate.md)
read, so **sourmash is not needed to compare sketches**, only to make
them. If you prefer sourmash’s own numbers, or already have its output,
[`smash_read_compare()`](https://bjklab.github.io/smash2lab/reference/smash_read_compare.md)
reads them ([below](#using-sourmash-compare)). Either way,
[`smash_compare_plot()`](https://bjklab.github.io/smash2lab/reference/smash_compare_plot.md)
plots the comparisons.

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

## Compare every pair of samples

Comparisons need one sketch per sample, all with the same k-mer size, so
choose a setting in
[`smash_aggregate()`](https://bjklab.github.io/smash2lab/reference/smash_aggregate.md).
For sketches of reads, drop the k-mers of sequencing errors with
`min_abundance` (see
[`vignette("smash-aggregate")`](https://bjklab.github.io/smash2lab/articles/smash-aggregate.md));
the example sketches already are.

``` r

library(smash2lab)

sketches <- smash_aggregate(smash_example("signatures"),
                            metadata = smash_example("runs"), k = 31)

cmp <- smash_compare(sketches)
cmp
#> # A tibble: 306 × 24
#>    sample_1    sample_2    n_hashes_1 n_hashes_2 n_shared  jaccard containment
#>    <chr>       <chr>            <int>      <int>    <dbl>    <dbl>       <dbl>
#>  1 SRR41520862 SRR41520863      15752      10090     1423 0.0583      0.0903  
#>  2 SRR41520862 SRR41520865      15752      13620     2077 0.0761      0.132   
#>  3 SRR41520862 SRR41520867      15752      14592     1579 0.0549      0.100   
#>  4 SRR41520862 SRR41520868      15752      12638     5720 0.252       0.363   
#>  5 SRR41520862 SRR41520869      15752      12422     1260 0.0468      0.0800  
#>  6 SRR41520862 SRR41520870      15752       4485      553 0.0281      0.0351  
#>  7 SRR41520862 SRR41520873      15752       1806       10 0.000570    0.000635
#>  8 SRR41520862 SRR41520874      15752       1579       28 0.00162     0.00178 
#>  9 SRR41520862 SRR41520876      15752      15637     1575 0.0528      0.1000  
#> 10 SRR41520862 SRR41520878      15752       7538     1129 0.0509      0.0717  
#> # ℹ 296 more rows
#> # ℹ 17 more variables: max_containment <dbl>, avg_containment <dbl>,
#> #   angular_similarity <dbl>, jaccard_ani <dbl>, containment_ani <dbl>,
#> #   max_containment_ani <dbl>, avg_containment_ani <dbl>, sample_type_1 <chr>,
#> #   sample_type_2 <chr>, species_1 <chr>, species_2 <chr>,
#> #   sample_source_1 <chr>, sample_source_2 <chr>, host_subject_id_1 <chr>,
#> #   host_subject_id_2 <chr>, collection_date_1 <date>, …
```

There is one row per *ordered* pair of samples, so each pair appears
twice (`sample_1`–`sample_2` and `sample_2`–`sample_1`), and the
samples’ subject, date, type, species and source are carried along with
the suffixes `_1` and `_2`. The similarities are those of
`sourmash compare`:

| Column | `sourmash compare` | Meaning |
|----|----|----|
| `jaccard` | `--ignore-abundance` | shared hashes / all hashes of the two |
| `angular_similarity` | (default, with abundances) | similarity of the k-mer abundance profiles |
| `containment` | `--containment` | fraction of `sample_1`’s hashes found in `sample_2` |
| `max_containment`, `avg_containment` | `--max-containment`, `--avg-containment` | the larger, or the mean, of the two containments |
| `jaccard_ani`, `containment_ani`, `max_containment_ani`, `avg_containment_ani` | with `--ani` | the average nucleotide identity (ANI) estimated from each |

`n_shared` is the number of hashes in common, and `n_hashes_1` and
`n_hashes_2` the sizes of the two sketches.

Comparisons are computed with a sparse matrix of hashes, so thousands of
isolate sketches compare in seconds. Large metagenome sketches are
slower: `downsample` in
[`smash_aggregate()`](https://bjklab.github.io/smash2lab/reference/smash_aggregate.md)
makes them smaller.

### Which similarity?

- **Metagenomes:** `angular_similarity` (which weighs each k-mer by its
  abundance, so dominant organisms count most) or `jaccard` (presence
  only, so rare organisms count as much as dominant ones). Containment
  of one metagenome in another is rarely useful, because each holds many
  k-mers of its own.
- **Isolates:** an ANI estimate. Isolates of the same species typically
  share 95% ANI or more, and of the same strain 99.5% or more (99.9% or
  more for recent transmission). `max_containment_ani` is robust to
  differences in genome size, such as plasmids carried by one isolate
  only. Strain-level comparisons are best at k = 51, with isolates
  sketched at a small `scaled` (e.g. 100), so that each sketch holds
  thousands of hashes.
- **An isolate against a metagenome:** `containment` of the isolate in
  the metagenome (`sample_1` the isolate, `sample_2` the metagenome),
  the fraction of the isolate’s genome found in the community.

## A matrix of similarities

The default plot is a samples x samples matrix. With `subject`, the
samples are grouped into blocks by subject, and ordered by `time` within
them, so comparisons within a subject sit on the diagonal blocks:

``` r

smash_compare_plot(cmp, "angular_similarity", subject = "host_subject_id",
                   time = "collection_date")
```

![Matrix of angular similarity between the 18 metagenomes, in blocks by
subject.](smash-compare_files/figure-html/matrix-1.png)

[`smash_compare_matrix()`](https://bjklab.github.io/smash2lab/reference/smash_compare_matrix.md)
gives the same as a plain matrix, laid out as `sourmash compare` lays it
out, e.g. for clustering:

``` r

m <- smash_compare_matrix(cmp, "angular_similarity")
round(m[1:4, 1:4], 3)
#>             SRR41520862 SRR41520863 SRR41520865 SRR41520867
#> SRR41520862       1.000       0.106       0.087       0.184
#> SRR41520863       0.106       1.000       0.278       0.144
#> SRR41520865       0.087       0.278       1.000       0.116
#> SRR41520867       0.184       0.144       0.116       1.000

plot(hclust(as.dist(1 - m), method = "average"), xlab = "", sub = "",
     main = "Angular distance, average linkage")
```

![Dendrogram of average-linkage clustering of the 18 samples on angular
distance.](smash-compare_files/figure-html/cluster-1.png)

## Within and between subjects

`type = "distribution"` plots the similarity of every pair of samples as
a histogram, split into pairs from the same subject and pairs from
different subjects, with the median of each. If samples from the same
subject are more alike than samples from different subjects, the two
distributions separate:

``` r

smash_compare_plot(cmp, "angular_similarity", type = "distribution",
                   subject = "host_subject_id")
```

![Histograms of angular similarity between pairs of samples from the
same subject and from different
subjects.](smash-compare_files/figure-html/distribution-1.png)

Here pairs of samples from the same subject have a median angular
similarity of about 0.22, against 0.05 for pairs from different
subjects: each subject’s microbiome is, at the level of 31-mers, largely
its own.

`group` compares like with like: a panel for each group, using only
pairs of samples from the same group. For metagenomes, the source (a
stool swab is best compared with other stool swabs); for isolates, the
species, so that same-strain pairs stand out against the background of
same-species pairs:

``` r

smash_compare_plot(cmp, "angular_similarity", type = "distribution",
                   subject = "host_subject_id", group = "sample_source")
```

![Histograms of angular similarity within each swab type, split by same
or different
subject.](smash-compare_files/figure-html/distribution-group-1.png)

The dashed line is the `threshold` (by default the 95th percentile of
the similarity, or 0.995 for ANI estimates); set it to a value that
means something for your question, such as a strain-level ANI cutoff.

## Ordination

`type = "ordination"` places the samples by a principal coordinates
analysis (PCoA) of the distances 1 - similarity, coloured by subject.
Samples from the same subject that sit together share more of their
k-mers than with other subjects’ samples:

``` r

smash_compare_plot(cmp, "angular_similarity", type = "ordination",
                   subject = "host_subject_id", shape = "sample_source")
```

![PCoA of angular distance between the 18 samples, coloured by subject
and shaped by swab
type.](smash-compare_files/figure-html/ordination-1.png)

With `group`, each group gets its own ordination, in its own panel; for
isolates, `group = "species"` gives one PCoA per species, as in a figure
of within-species strain structure.

## A network of similar pairs

`type = "network"` joins samples whose similarity is at least
`threshold`: candidate shared strains, or transmission events. By
default samples are placed by the PCoA, but the most similar samples
then sit almost on top of one another, hiding the lines between them;
`layout = "circle"` spreads them out:

``` r

smash_compare_plot(cmp, "angular_similarity", type = "network",
                   subject = "host_subject_id", shape = "sample_source",
                   layout = "circle")
#> Joining samples with angular_similarity >= 0.74 (set `threshold` to change).
```

![Network of the 18 samples, placed in a circle, with lines joining
pairs above the 95th percentile of angular
similarity.](smash-compare_files/figure-html/network-1.png)

Of the eight pairs joined here, two are GOL_017’s own stool and
perirectal swabs, but four are skin (groin and axilla) swabs from
different subjects, and two join skin swabs to a small perirectal
sketch. The skin swabs have the smallest sketches (under 2,500 hashes at
this `scaled`), and look alike across subjects in their abundance
profiles: a reminder to compare like with like (`group`), and to read
high similarity between low-biomass samples with care.

For the directional `containment` and `containment_ani`, arrows point
from each sample to the samples it is contained in: from an isolate to
the metagenomes that hold its genome, for example.

## Isolates, strains and transmission

For a study of isolates, the same steps answer the transmission
question. With a run table of a Microbe BioProject,
[`smash_aggregate()`](https://bjklab.github.io/smash2lab/reference/smash_aggregate.md)
gives each isolate its species, and a typical analysis is:

``` r

isolates <- smash_aggregate("data/smash", metadata = "data/runs.csv",
                            k = 51, min_abundance = 3)
cmp <- smash_compare(isolates)

# same-strain pairs: ANI of 99.5% or more
strain_pairs <- cmp[cmp$species_1 == cmp$species_2 &
                      cmp$max_containment_ani >= 0.995 &
                      cmp$sample_1 < cmp$sample_2, ]

# within-species distributions: same subject versus different subjects
smash_compare_plot(cmp, "max_containment_ani", type = "distribution",
                   subject = "host_subject_id", group = "species",
                   threshold = 0.995)

# one PCoA per species, coloured by subject
smash_compare_plot(cmp, "jaccard", type = "ordination",
                   subject = "host_subject_id", group = "species")

# candidate transmission: isolates joined at strain-level ANI
smash_compare_plot(cmp, "max_containment_ani", type = "network",
                   subject = "host_subject_id", shape = "species",
                   threshold = 0.995, sample_label = "sample_source")
```

Pairs from different subjects above the strain threshold are the
candidate transmissions; check their dates (`collection_date_1`,
`collection_date_2`) and sources against
[`smash_timeline()`](https://bjklab.github.io/smash2lab/reference/smash_timeline.md)
([`vignette("smash-timeline")`](https://bjklab.github.io/smash2lab/articles/smash-timeline.md)),
and their shared hashes with
[`smash_heatmap()`](https://bjklab.github.io/smash2lab/reference/smash_heatmap.md)
([`vignette("smash-heatmap")`](https://bjklab.github.io/smash2lab/articles/smash-heatmap.md)).

## Using sourmash compare

If you prefer `sourmash compare` itself, run it in the `smash_env` conda
environment that sra2lab made for sketching
([`sra2lab::setup_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/setup_conda.html)),
from R with [`system2()`](https://rdrr.io/r/base/system2.html), and read
its CSV with
[`smash_read_compare()`](https://bjklab.github.io/smash2lab/reference/smash_read_compare.md).
This chunk runs only where sra2lab and its `smash_env` are installed:

``` r

conda <- sra2lab::conda_bin()
sigs <- list.files(smash_example("signatures"), pattern = "_k31_",
                   full.names = TRUE)
out <- tempfile(fileext = ".csv")

system2(conda, c("run", "-n", "smash_env",
                 "sourmash", "-q", "compare", "-k", "31",
                 "--ignore-abundance", "--csv", out, sigs),
        stdout = FALSE, stderr = FALSE)   # drop sourmash's progress output

sm <- smash_read_compare(out, metric = "jaccard", data = sketches)
sm
```

`data` matches sourmash’s signature names to the samples, and carries
their metadata along, so `sm` plots exactly like `cmp`. The two agree to
machine precision:

``` r

both <- merge(sm, cmp[, c("sample_1", "sample_2", "jaccard")],
              by = c("sample_1", "sample_2"), suffixes = c("_sourmash", "_r"))
max(abs(both$jaccard_sourmash - both$jaccard_r))
```

Other options of `sourmash compare` map to `metric` as in the table
above: drop `--ignore-abundance` for `"angular_similarity"`, use
`--containment` for `"containment"` (or `--max-containment`,
`--avg-containment`), and add `--ani` for the ANI estimates
(`"containment_ani"`, …). For `--distance-matrix` output, add
`distance = TRUE`.

## Customising and saving

All plots are ggplots, with the plotted values in their `data` element:

``` r

p <- smash_compare_plot(cmp, "angular_similarity", type = "ordination",
                        subject = "host_subject_id")
ggplot2::ggsave("figs/pcoa_k31.pdf", p, width = 7, height = 5)

# the comparisons themselves
readr::write_csv(cmp, "data/smash_compare_k31.csv")
```
