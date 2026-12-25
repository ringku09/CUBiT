# cubit

Analyze codon usage bias in R, compare samples and visualize genome features. Start with coding sequences in FASTA format, named DNA sequences or NCBI nucleotide accessions.

[Package website](https://ringku09.github.io/cubit/) · [Getting started](https://ringku09.github.io/cubit/getting-started.html) · [Function reference](https://ringku09.github.io/cubit/reference.html) · [Genome gallery](https://ringku09.github.io/cubit/gallery.html)

## Installation

Use R 4.1 or newer. The core analyses use packages included with R.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("ringku09/cubit", upgrade = "never")
library(cubit)
packageVersion("cubit")
```

To install a locally built source archive, run `install.packages(file.choose(), repos = NULL, type = "source")` and select the `.tar.gz` file.

## Cross-genome analysis and codon context in 0.9.0

Use genomeCUB for all supplied coding sequences in each sample. Provide a
named list, named coding FASTA paths via file, or nucleotide IDs via accession.
Use one translation table per call. This workflow accepts coding sequences
in reading order and does not predict genes from unannotated genomic DNA.
The older genes = "all" setting in cubit retains its mitochondrial meaning.

    samples <- list(A=c(x1="GCTGCC",y="TTTTAA"),B=c(X="GCT",Y="TTC"))
    g <- genomeCUB(samples, code=11)
    g$summary
    g$quality
    p <- sharedGenePanel(samples, code=11, aliases=c(x1="X"))
    p$mapping
    p$analysis$quality

Shared names require independent orthology checks. Supply explicit genes to
audit missing loci. Duplicate names remain visible. Review alternative
transcripts and translation exceptions before pooling records.

    x <- c(a="GCTGCTGCC",b="GCCGCT",c="GGTGGAGGG")
    codonPairCounts(x)
    subset(codonPairBias(x), observed > 0)
    plotCodonPairs(x)
    dinucleotideByFrame(x)
    get_CBI(x, optimal="GCT")
    clusterCodons(x)$group
    set.seed(123)
    bootstrapCUB(c(0.3,0.4,0.5,0.6), unit=c("A","A","B","C"))

Pair counts never cross CDS boundaries. Enrichment uses independent endpoint
frequencies and is descriptive. Specify preferred codons from an independent
reference for CBI. Resample independent units when estimating uncertainty.

## Comparative analyses in 0.8.0

[Feature comparison](pkgdown/COMPARISON.md) · [CSV table](pkgdown/comparison.csv) · [Validation scripts](tests)

```r
s <- c(a="GCTGCT", b="GCTGCC", c="GCCGCC", d="GCGGCC")
fit <- cubit(s)
fit$summary$GC4d
fit$amino_acids
groups <- c("A","A","B","B")
cmp <- compareRSCU(fit, groups)
cmp$means
plotRSCUDistribution(cmp, "GCT")
get_rscu(s, pseudocount=1, include_stops=TRUE)
weightedRSCU(fit, weights=c(a=1,b=2,c=3,d=1))
plotCodonWindows(codonWindows("ATGGCTGCCTTTTAA", width=2))
```

Short examples illustrate the API. Use independent biological replicates for
inference. Pooled counts and overlapping windows cannot replace replicates.
Supply measured half-lives to `codonStability()`, reference codons to `get_Fop()`
or relative codon weights to `get_tAI()`. No default tRNA pool is assumed.

Optional integrations are installed separately. Install Bioconductor packages
before cubar. The base workflow remains usable without these dependencies.

```r
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(c("Biostrings", "coRdon"))
install.packages("cubar")
```

Use `coRdonTable()` to attach KO/COG labels, `annotatedEnrichment()` for category tests,
`coRdonIndices()` for additional bias measures, `trnaProfile()` for
standard-code pairing, `codonAssociations()` for a measured gene score and
`codonDeviation()` with supplied weights. Cite each engine used. A named
64-entry map can be passed to core calculations such as `codonCounts()`.
Named custom maps do not enable new organelle-specific annotation rules,
start-codon reassignment or custom translation in the optional bridges.

## Function help

Each exported function has its own help page, including arguments, return values,
examples and links to related functions. Try these commands after loading cubit.

```r
?cubit
?extractGenes
?calculateCAI
example("plotGenome", package = "cubit")
help(package = "cubit")
```

For contributors, edit the roxygen2 comments above the function definition.
Regenerate the help pages and namespace before building the
[website](pkgdown/README.md). Keep network calls inside `\dontrun{}` in examples.

## Audit and compare vertebrate mitogenomes

```r
library(cubit)
set.seed(42)
ids <- c("AB266452", "MZ359215", "NC_053755", "PP003926", "NC_009421")
fit <- cubit(accession = ids, genome_type = "mitochondrial", code = 2,
             genes = "all", analysis = "both", quality_control = TRUE,
             statistical_tests = TRUE, sensitivity = TRUE, B = 1999)
fit$metadata
table(fit$quality$status)
fit$concatenated$summary
fit$tests$enc
fit$sensitivity
strandAnalysis(fit)
codonPreference(fit)
exportCUB(fit, "results")
cubitReport(fit, "analysis.html")
```

Here `genes = "all"` requests the 13 vertebrate mitochondrial protein-coding genes.
Use `code = "auto"` to require a consistent annotated translation table.
For offline work, replace `accession = ids` with
`x = readGenBank(paste0(ids, ".gb"))`. Use one record per file.
The GenBank reader supports contiguous CDS intervals on either strand.
It rejects compound locations. For spliced genes supply oriented CDS FASTA.
Use `compareAnnotations()` on two single-record imports with identical DNA.

Inspect `fit$quality` before interpreting results. The gene summary includes every
passing gene. Separate and concatenated analyses use the same complete panels.
In both mode tests and estimator comparisons apply to concatenated sequences.
Use separate mode to run them per gene. Strand summaries are descriptive because
gene identity and strand can be confounded. For group tests, supply labels to
`compareCUB()` in retained sample order. P2 component counts are available in
`fit$concatenated$p2`. For CAI, specify reference CDS with `calculateCAI()`.
Pooled references measure similarity to the sample pool.

Under code 2, `expectedENC()` simulates synonymous choices conditional on
amino acid totals. Uniform weights test equal synonymous usage. Supply
independently justified background weights to model a different null.
A departure alone cannot establish selection or quantify mutation pressure.
Sensitivity compares Wright-style and Sun-style ENC estimates. Preserve
the seed, B, input records and version information for reproducibility.

The [offline validation script](inst/examples/validate-agamids.R) uses 34
archived accessions and four linked records. Pass the record directory and
optionally the reference window CSV as command-line arguments. The archived
data gave 431 passing genes out of 442 and 29 complete panels. The script also
checks seven annotation differences and 16,560 circular windows on AB262447.2.
New NCBI annotation revisions may change these results.

## Select genes across accessions

```r
ids <- c("NC_012920.1", "NC_001643.1", "NC_001645.1",
         "NC_001646.1", "NC_002082.1")
panel <- cubit(accession = ids, genes = c("ND1", "COI", "cytb"),
               code = 2, analysis = "both")
plotGeneCoverage(panel)
panel$quality
panel$separate$COX1$summary
panel$concatenated$summary
```

With code 2, mitochondrial aliases resolve to canonical symbols. The gene order
above is ND1, COX1, CYTB. A partial chimpanzee ND1 excludes that sample from
this matched comparison. Inspect the quality table before interpreting the
results. Omit `genes` to keep the existing whole-input workflow.

Optional `infer_missing = TRUE` searches both strands of the target mitochondrial
genome using validated donor sequences. Inspect `panel$inferred_genes` before
approving any inferred interval. See the [guide](vignettes/getting-started.Rmd)
and [masked annotation test](inst/examples/masked-genes.R) for scope and limitations.

## Migrating from the former package name

Restart R before installing. On Windows or other case-insensitive file systems,
remove the previous installation of `CUBiT` from the target library first if present.
Use `library(cubit)` and `cubit::cubit()` in scripts. The former function name
`CUBiT()` remains available after loading `cubit`. Change old namespace qualifiers
and package arguments to lowercase.

## Comparative graphics

Use `rscu_plot3()` for stacked bars. The annotated version includes the codon key.
For long panels, average within a scientifically relevant group or subset the
matrix to a few families. Matrix rows represent samples.

```r
library(cubit)
dna <- c(a="GCTGCCGCA", b="GCCGCCGCG", c="GCAGCAGCT")
fit <- cubit(dna)
print(rscu_plot3(fit, average=TRUE, annotate=TRUE))
plot_heatmap(fit$counts[,c("GCT","GCC","GCA","GCG")])
plotRSCUHeatmap(fit$rscu[,c("GCT","GCC","GCA","GCG")])
```

For vertebrate mitochondria, give the whole result from `cubit(..., code=2)`
to `plotENC()` and `rscu_plot3()`, or pass `code=2` with a plain table.
Use `plotENCRatio(encTest(fit))` with sufficiently long sequences.
See [worked examples](inst/examples/plots.R) for grouped plots and trees.
The general `plot_heatmap(x, group=NULL, cluster=FALSE)` accepts a numeric
matrix without any experimental metadata.

## Statistical inference

[Choose a statistical test](https://ringku09.github.io/cubit/statistical-tests.html)
for a specific null hypothesis. Use counts for conditional tests and one row per
independent replicate for group comparisons. Supply a block for matched samples.

```r
library(cubit)
set.seed(42)
dna <- c(A = "TTTTTCTTCTTC", B = "TTTTTTTTTTTC")
globalBiasTest(dna)
codonBiasTest(dna)
codonHomogeneityTest(dna)
codonEnrichmentTest(dna)
```

See `?encTest` and `?pr2Test` for ENC and PR2 tests, replicate-level differential
usage, post hoc comparisons, diagnostic tests, correlations, phylogenetic
neutrality regression, PERMANOVA, dispersion, global RDA and Mantel tests.
A departure from equal synonymous usage cannot distinguish mutation from selection.

## Package vignettes

The R source archive built with vignettes includes four HTML guides and their R scripts.
To build the guides from GitHub, install Pandoc and run the following commands.

    install.packages(c("knitr", "rmarkdown"))

    remotes::install_github("ringku09/cubit", build_vignettes = TRUE,
                            upgrade = "never")

Open the guides in R after installation.

    browseVignettes("cubit")
    vignette("getting-started", package = "cubit")
    vignette("comparative-analysis", package = "cubit")
    vignette("genome-maps", package = "cubit")

    vignette("statistical-tests", package = "cubit")

1. [Getting started](vignettes/getting-started.Rmd) covers quality checks, FASTA, optional NCBI retrieval, codon tables and export.
2. [Comparative analysis](vignettes/comparative-analysis.Rmd) covers log ratios, ordination, group contrasts and bootstrap uncertainty.
3. [Genome maps](vignettes/genome-maps.Rmd) covers five layouts, feature matching, quantitative tracks and PDF export.
4. [Statistical tests](vignettes/statistical-tests.Rmd) covers null models, designs and interpretation.

The R Markdown guides use knitr and rmarkdown to render HTML. The optional
network example is excluded from package builds and tests.

## Quick start

    library(cubit)
    x <- c(first="GCTGCCGCA", second="GCGGCTGCC")
    result <- cubit(x)
    result$quality
    result$summary
    plotRSCU(result$rscu)
    demoGenome("circular")
    demoGenome("linear", file = "linear.pdf")
    demoGenome("genomewide")
    demoGenome("ideogram")
    demoGenome("comparative")
    help("cubit")

## Inputs and interpretation

Use cubit(file = "genes.fa", code = 1) for already oriented, in-frame coding sequences.
Use validateCDS(readFASTA("genes.fa")) before analysis. Full genomic FASTA is suitable
for plotGenome(sequence = "reference.fa") and does not imply gene annotation.
Supply a separate feature table with 1-based start/end, strand, type, label and any
precomputed quantitative tracks. For a circular record specify topology = "circular".
The five demonstrations are synthetic.

cubit(accession = id, code = 2) requests existing annotated coding sequences
from NCBI for a nucleotide record with vertebrate mitochondrial coding.
The optional online path depends on NCBI availability. Confirm genetic codes and
annotation completeness independently. No gene prediction or assembly download.
Choose one translation table per analysis. Tables 1, 2 and 11 are built in. Other IDs require Biostrings. Do not mix different translation tables.
Initiation exceptions and recoding are unsupported. Gene selection accepts annotated terminal T, TA or AG fragments with a matching TERM qualifier under table 2.
Terminal stops are removed from summaries. Exclusions remain in the quality table.
Absent families give undefined RSCU. ENC is a bounded, class-stratified estimate
and is missing when a required degeneracy class has insufficient observations.
The analytical ENC expectation uses standard sense families (tables 1 and 11). PR2 uses all third positions.

Use sample-by-feature numeric matrices for comparisons. Bootstrap intervals require
independent rows. Network edges are descriptive. Compare indices only after
accounting for direction and scale. Selected calculation checks are documented in the [comparison](pkgdown/COMPARISON.md).

## Provenance

Based on ringku09/mtDNAagamid at 3929957b90dcbd158ceb69b6c7be312e3e52747d.
See inst/MIGRATION.txt for names and changes. Legacy functions are indexed rather
than automatically executed. The public interfaces and return shapes have changed.
No data, external packages or scripts are downloaded at package startup.

## Development

    R CMD build .
    R CMD check --no-manual cubit_0.9.0.tar.gz

The tests in tests/offline.R run without a network. See the help page for usage.
See [LICENSE](LICENSE) for copyright and distribution terms.

## Original study functions

cubit 0.9.0 exports 181 names (180 functions and one compatibility wrapper) including 67 distinct names from the in-scope
mtDNAagamid scripts. See [the migration inventory](inst/MIGRATION.txt) for the
source of each name. The historical text file is retained for comparison.
The package uses revised implementations and return types.

    install.packages(c("ape", "ggplot2", "patchwork", "pheatmap"))
    library(cubit)
    extract_codon_region("CATGCTAACCTAA")
    getResult(c("A","B","C"), list(sample1=c("B","C","A")))
    rscu_plot2(rusc_seq("GCTGCCGCA"))

The four optional packages enable trees and publication graphics. For unaligned
data install ClustalW, Clustal Omega or MUSCLE 5 separately and put the selected
executable on PATH. For existing alignments, use the following example.

    seqs <- c(a="ACGTACGTACGT", b="ACGTACGTACGA",
              c="ACGTACGCACGA", d="ACGTACGCACGT")
    tree <- get_tree(seqs, align_method="none")
    tree$tip.label

- By default get_seq returns CDS grouped by accession. Explicit all_pcgs=TRUE
  selects records with 13 CDS and groups them by gene tag. FALSE retains all
  records and uses NA for missing genes. A count alone does not establish completeness.
- get_tree returns a phylo object and can draw it directly.
- gene_heatmap and tgx_heatmap expect a numeric probe-by-sample matrix with
  probe row names, and metadata with sample_id, compound, dose and time.
  They summarize supplied values. Provide precomputed log fold changes and
  mapped probe labels if these are needed in the figure.
- Landmark inputs use X1, Y1, Z1, X2, Y2, Z2 and so on. Angles are in degrees.
- sim_dna and generate_random_dna sample uniform independent bases.
  They do not simulate an evolutionary process.

Run tests/offline.R and tests/migration.R after installation for offline checks.

## Audit supplied codon optimization outputs

Version 0.8.1 adds paired translation checks, synonymous change summaries
and a graphical audit. Supply outputs from any methods under distinct names.
The example uses short synthetic fixtures. Labels describe provenance only.
The functions do not run external optimizers or predict expression.

    original <- c(a="GCTAAA", b="GGT")
    supplied <- list(A=original, B=c(b="GGA", a="GCCAAA"))
    audit <- benchmarkOptimization(original, supplied, code=1)
    audit$details
    audit$summary
    plotOptimization(audit)

Use one static translation table per comparison. IDs must match across methods.
The denominator for change summaries is the intersection of passing IDs.
Check same_stop separately when the identity of the terminal codon matters.
