# CUBiT

An R toolkit for descriptive codon usage analysis, comparisons and genome plots.
Development release 0.1.0. R 4.1 or newer. Core functions use only packages distributed with R.

[Open the private CUBiT website](https://cubit-r.dr-md-masud-8590.chatgpt.site) · [Website files](docs/) · [R Markdown guides](vignettes/)

The hosted website requires the owner’s sign-in. Repository collaborators can download the repository ZIP, extract it and open `docs/index.html` in a browser.

## Installation

With repository access and an authenticated GitHub client in R:

    remotes::install_github("ringku09/CUBiT", upgrade = "never")

From a local R source archive, with no GitHub credentials:

    install.packages("CUBiT_0.1.0.tar.gz", repos = NULL, type = "source")

## Package vignettes

The R source archive built with vignettes includes three HTML guides and their R scripts.
From GitHub, enable vignette building with knitr, rmarkdown and Pandoc installed:

    remotes::install_github("ringku09/CUBiT", build_vignettes = TRUE,
                            upgrade = "never")

After installation:

    browseVignettes("CUBiT")
    vignette("getting-started", package = "CUBiT")
    vignette("comparative-analysis", package = "CUBiT")
    vignette("genome-maps", package = "CUBiT")

1. [Getting started](vignettes/getting-started.Rmd) covers quality checks, FASTA, optional NCBI retrieval, codon tables and export.
2. [Comparative analysis](vignettes/comparative-analysis.Rmd) covers log ratios, ordination, group contrasts and bootstrap uncertainty.
3. [Genome maps](vignettes/genome-maps.Rmd) covers five layouts, feature matching, quantitative tracks and PDF export.

The R Markdown guides use knitr and rmarkdown to render HTML. The optional
network example is excluded from package builds and tests.

## Quick start

    library(CUBiT)
    x <- c(first="GCTGCCGCA", second="GCGGCTGCC")
    result <- CUBiT(x)
    result$quality
    result$summary
    plotRSCU(result$rscu)
    demoGenome("circular")
    demoGenome("linear", file = "linear.pdf")
    demoGenome("genomewide")
    demoGenome("ideogram")
    demoGenome("comparative")
    help("CUBiT")

## Inputs and interpretation

Use CUBiT(file = "genes.fa", code = 1) for already oriented, in-frame coding sequences.
Use validateCDS(readFASTA("genes.fa")) before analysis. Full genomic FASTA is suitable
for plotGenome(sequence = "reference.fa") and does not imply gene annotation.
Supply a separate feature table with 1-based start/end, strand, type, label and any
precomputed quantitative tracks. For a circular record specify topology = "circular".
The five demonstrations are synthetic.

CUBiT(accession = id, code = 2) requests existing annotated coding sequences
from NCBI for a nucleotide record with vertebrate mitochondrial coding.
The optional online path depends on NCBI availability. Confirm genetic codes and
annotation completeness independently. No gene prediction or assembly download.
Choose one table per analysis (1, 2 or 11). Do not mix different translation tables.
No special treatment of initiation, recoding or partial terminal triplets.
Terminal stops are removed from summaries. Exclusions remain in the quality table.
Absent families give undefined RSCU. ENC is a bounded, class-stratified estimate
and is missing when a required degeneracy class has insufficient observations.
The ENC expectation curve applies to table 1. PR2 uses all third positions.

Use sample-by-feature numeric matrices for comparisons. Bootstrap intervals require
independent rows. Network edges are descriptive. Compare indices only after
accounting for direction and scale. Functions are research software and have not
been benchmarked for equivalence with other packages.

## Provenance

Based on ringku09/mtDNAagamid at 3929957b90dcbd158ceb69b6c7be312e3e52747d.
See inst/MIGRATION.txt for names and changes. Legacy functions are indexed rather
than automatically executed. The public interfaces and return shapes have changed.
No data, external packages or scripts are downloaded at package startup.

## Development

    R CMD build CUBiT
    R CMD check --no-manual CUBiT_0.1.0.tar.gz

The tests in tests/offline.R run without a network. See the help page for usage.
Private working copy. Confirm authorship, terms and maintainer details before release.

## Original study functions

The historical definitions that were not ported are retained as non-executing
reference text in inst/legacy-functions.R.txt, grouped by source script with
source-prefixed names. They may rely on global objects, other libraries and
the original project. They are not supported replacements for exported functions.
Review the installed file with:

    file.show(system.file("legacy-functions.R.txt", package = "CUBiT"))

## Package website

The [website build instructions](pkgdown/README.md) explain how to generate the guides, searchable function reference and genome map gallery from this checkout.
