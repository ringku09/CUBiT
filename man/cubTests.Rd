\name{cubTests}
\alias{cubTests}
\alias{codonBiasTest}
\alias{globalBiasTest}
\alias{codonEnrichmentTest}
\alias{codonHomogeneityTest}
\alias{pr2Test}
\alias{encTest}
\alias{cubGroupTest}
\alias{cubPostHoc}
\alias{differentialCodonTest}
\alias{cubDiagnostics}
\alias{cubCorrelationTest}
\alias{neutralityTest}
\alias{cubProfileTest}
\alias{cubRdaTest}
\alias{cubMantelTest}
\title{Statistical tests for codon usage bias}
\description{Conditional count tests, replicate-level comparisons, regression and multivariate permutation tests.}
\usage{
codonBiasTest(x, code = NULL, method = "auto", background = NULL, B = 1999L,
    adjust = "BH")
globalBiasTest(x, code = NULL, background = NULL, B = 1999L, adjust = "BH")
codonEnrichmentTest(x, code = NULL, background = NULL, adjust = "BH")
codonHomogeneityTest(x, code = NULL, method = "auto", B = 1999L, adjust =
    "BH")
pr2Test(x, code = NULL, fourfold = TRUE, adjust = "BH")
encTest(x, code = NULL, background = NULL, B = 1999L, adjust = "BH")
cubGroupTest(x, group, method = "auto", block = NULL, B = 1999L, adjust =
    "BH")
cubPostHoc(x, group, method = "auto", block = NULL, B = 1999L, adjust =
    "holm")
differentialCodonTest(x, group, code = NULL, method = "permutation", block =
    NULL, B = 1999L, adjust = "BH")
cubDiagnostics(x, group = NULL, adjust = "BH")
cubCorrelationTest(x, method = "spearman", adjust = "BH")
neutralityTest(x, slope = 0, tree = NULL)
cubProfileTest(x, group, method = "permanova", block = NULL, B = 1999L,
    pseudocount = 0.5)
cubRdaTest(x, predictors, block = NULL, B = 1999L, pseudocount = 0.5)
cubMantelTest(x, y, method = "pearson", B = 1999L)
}
\arguments{
\item{x}{For codon tests, coding DNA strings, a cubit analysis with counts or a matrix of raw counts with all sense codons as columns. For group tests, diagnostics and correlations, numeric vector or numeric matrix of indices. For profiles and RDA, nonnegative matrix. For neutrality, coding DNA, analysis or data frame with GC3 and GC12. For Mantel, a labelled distance matrix or dist object. Rows are samples.}
\item{code}{Translation table 1, 2 or 11. Defaults to the analysis code or 1.}
\item{method}{Test name. See Details for choices by function.}
\item{background}{Fixed positive weights named for every sense codon, normalized within each family. Default is uniform.}
\item{B}{Positive integer number of simulations or permutations. Set the random seed before calling for reproducibility.}
\item{adjust}{Method for stats::p.adjust across nonmissing tests within this call, usually BH, Holm (holm) or none.}
\item{fourfold}{Use only synonymous fourfold blocks sharing the first two bases. FALSE includes all sense codons.}
\item{group}{Group labels in sample order. Factor levels determine contrast order. At least two replicates per group.}
\item{block}{Optional matched set identifier per row. Each set contains each group once. For RDA only, arbitrary exchangeability strata are permitted.}
\item{slope}{Null slope of GC12 on GC3.}
\item{tree}{Optional rooted ape phylo with branch lengths, positive definite Brownian covariance and tips matching the id column exactly.}
\item{predictors}{Numeric vector or data frame of complete explanatory variables in sample order.}
\item{pseudocount}{Value added before the centered log ratio (CLR) transformation.}
\item{y}{Second distance matrix with the same sample labels.}
}
\details{
\code{codonBiasTest} tests within-family preferences. The auto method uses exact
two-sided binomial tests for two codons, multinomial simulation if any expected
count is below five for larger families, and Pearson chi-square otherwise.
Explicit methods are chisq, G (asymptotic likelihood ratio) and simulate.
\code{globalBiasTest} sums family Pearson statistics per sample and simulates
independent multinomials conditional on each amino acid total.
\code{codonEnrichmentTest} uses marginal exact two-sided binomial tests.
\code{codonHomogeneityTest} compares samples within families, removing empty
margins. Auto selects Pearson for adequate expected counts, Fisher for sparse
two-by-two tables and fixed-margin Pearson simulation otherwise. Explicit
methods are chisq, G, fisher and simulate. Exact large tables may be expensive.
The displayed statistic is Pearson except for G, including when the p-value
comes from an exact test. Effects are Cohen's w or Cramer's V.

\code{pr2Test} tests A/(A+T) and G/(G+C) against one half at third positions.
\code{encTest} uses the lower tail of simulated effective numbers of codons
with amino acid totals fixed. Its limits are central 95 percent null quantiles.
Count tests assume independent choices under the specified model. They cannot
identify evolutionary causes or substitute for biological replication.

\code{cubGroupTest} supports wilcoxon, welch and student for two independent
groups, kruskal, anova and welch_anova for two or more. With complete matched
blocks use paired_t or signed_rank for two groups or friedman for two or more.
Auto selects rank tests. Permutation uses absolute mean difference or between-group
sum of squares, shuffling within blocks if supplied. Nonfinite entries remove
individual samples or entire matched sets per feature. Two-group estimates
are second minus first in factor order, using means, medians for rank tests,
or median paired differences for signed ranks. Rank tests concern distributions
or symmetric differences. \code{cubPostHoc} repeats two-group tests with joint
adjustment across all contrasts and features. \code{differentialCodonTest}
uses synonymous proportions per sample, treating absent families as missing.

\code{cubDiagnostics} checks Shapiro-Wilk normality (3 to 5000 observations)
and, with independent groups, Brown-Forsythe, Fligner-Killeen and Bartlett
variance tests. \code{cubCorrelationTest} uses pairwise finite values for
pearson, spearman or kendall correlations. \code{neutralityTest} uses a
two-sided slope t-test with ordinary least squares or Brownian phylogenetic
generalized least squares with fixed covariance. Slopes are associations.

\code{cubProfileTest} uses one-way permanova in Euclidean CLR space, or
dispersion (at least three replicates per group), a label permutation screen
using between-group sums of squares of mean distances to refitted centroids
with square root of n/(n-1) correction. This screen assumes exchangeable
profiles under the null. \code{cubRdaTest} tests all predictors jointly using
CLR redundancy analysis. Both pseudo-F tests rank permutations by equivalent
explained variance. Blocks restrict permutations only. \code{cubMantelTest}
uses absolute pearson, spearman or kendall correlation of lower triangles,
permuting sample labels jointly on rows and columns. Randomization p-values
include the observed statistic. Assess exchangeability before inference.
}
\value{A data frame with raw p-values (p), adjusted p-values for test families
(adjusted), and applicable statistics and effects. Lower and upper are pointwise
95 percent confidence limits when available, except for ENC. Undefined tests
give missing values or an error for invalid designs. Unrepresented families
are omitted from within-family and enrichment tests.}
\examples{
set.seed(12)
dna <- c(a="TTCTTCTTT", b="TTTTTTTTC")
codonBiasTest(dna)
globalBiasTest(dna, B=99)
cubGroupTest(c(2,4,5,8,9,12), rep(1:2, each=3), method="welch")
}
