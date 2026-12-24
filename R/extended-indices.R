#' Summarize GC at fourfold-degenerate third positions
#'
#' @param x Coding DNA, a cubit analysis or complete sense-codon counts by sample.
#' @param code Translation table number or custom map. NULL inherits the analysis code or uses 1.
#' @return Named fractions. Samples without eligible triplets have NA.
#' @details A block is eligible when all four triplets with the same first
#'   two bases encode one amino acid. This includes fourfold parts of sixfold families.
#' @family extended codon indices
#' @export
#' @examples
#' get_GC4d(c(a = "GCTGCC", b = "TTTTTC"))
get_GC4d <- function(x,code=NULL) {
    a <- .test_counts(x,code)
    m <- a$m
    aa <- geneticCode(a$code)[colnames(m)]
    blocks <- split(seq_along(aa),substr(names(aa),1,2))
    j <- unlist(Filter(function(i) length(i)==4 && length(unique(aa[i]))==1,blocks),
                use.names=FALSE)
    j <- as.integer(j)
    gc <- j[grepl("[GC]$",colnames(m)[j])]
    .ratio(rowSums(m[,gc,drop=FALSE]),rowSums(m[,j,drop=FALSE]))
}

#' Count amino acids or report their fractions by sample
#'
#' @inheritParams get_GC4d
#' @param relative If TRUE divide by the number of sense codons in each row.
#' @return Sample-by-amino-acid matrix in single-letter notation, excluding stops.
#' @family extended codon indices
#' @export
#' @examples
#' aminoAcidUsage("GCTGCCTTT", relative = FALSE)
aminoAcidUsage <- function(x,code=NULL,relative=TRUE) {
    a <- .test_counts(x,code)
    m <- a$m
    v <- t(rowsum(t(m),geneticCode(a$code)[colnames(m)]))
    if(relative) v/rowSums(v) else v
}

#' Match measurements to unique sample or codon IDs before combining them
#' @noRd
.align_measure <- function(v,ids) {
    if(!is.numeric(v) || !is.null(dim(v)) || is.null(names(v)) ||
       anyDuplicated(names(v)) || !setequal(names(v),ids) || any(!is.finite(v)))
        stop("Use a finite named numeric vector matching all identifiers exactly.")
    v[ids]
}

#' Pool codon usage with sample weights
#'
#' @inheritParams get_GC4d
#' @param weights Optional nonnegative numeric weights named by sample, such as abundance.
#' @param pseudocount Nonnegative amount added to each pooled codon count.
#' @param level Use "family" for amino acids or "block" to separate two-base prefixes.
#' @return A table with codon, amino acid, weighted count before smoothing and pooled RSCU.
#' @details Pooling counts weights long coding sequences more heavily.
#'   A family with no counts and no smoothing has undefined RSCU.
#' @family extended codon indices
#' @export
#' @examples
#' d <- weightedRSCU(c(a="GCT", b="GCC"), weights=c(b=2, a=1))
#' d[d$amino_acid=="A", ]
weightedRSCU <- function(x,weights=NULL,code=NULL,pseudocount=0,level="family") {
    a <- .test_counts(x,code)
    m <- a$m
    w <- if(is.null(weights)) rep(1,nrow(m)) else .align_measure(weights,rownames(m))
    if(any(w<0)||!any(w>0)||!is.numeric(pseudocount)||length(pseudocount)!=1L||
       !is.finite(pseudocount)||pseudocount<0) stop("Check weights and pseudocount.")
    n <- colSums(m*w)
    aa <- geneticCode(a$code)[names(n)]
    key <- if(match.arg(level,c("family","block"))=="block") paste(aa,substr(names(n),1,2)) else aa
    z <- n+pseudocount
    data.frame(codon=names(n),amino_acid=aa,count=n,rscu=.ratio(z,stats::ave(z,key)),row.names=NULL)
}

#' Calculate the fraction of optimal codons (Fop) for a specified set
#'
#' @inheritParams get_GC4d
#' @param optimal Unique DNA triplets from an independently defined reference set.
#' @return Named fractions among sense codons with synonymous alternatives.
#' @details The denominator includes all multi-codon families, even if no codon
#'   was selected in a family. A zero denominator returns NA.
#' @family extended codon indices
#' @export
#' @examples
#' get_Fop("ATGGCTGCCTTT", c("GCC","TTC"))
get_Fop <- function(x,optimal,code=NULL) {
    a <- .test_counts(x,code)
    j <- unlist(a$fam,use.names=FALSE)
    m <- a$m[,as.integer(j),drop=FALSE]
    if(!is.character(optimal)||!length(optimal)||anyDuplicated(optimal)||
       !all(optimal %in% colnames(m))) stop("Use unique codons from multi-codon families.")
    .ratio(rowSums(m[,optimal,drop=FALSE]),rowSums(m))
}

#' Calculate the tRNA adaptation index from relative codon weights
#'
#' @inheritParams get_GC4d
#' @param weights Relative weights in (0,1] named by all sense codons or a
#'   data frame with codon and w columns.
#' @return Named geometric means across all sense codons present per sample.
#' @details Weights must correspond to the translation system under study.
#'   Zero weights require a justified preprocessing decision.
#' @references dos Reis M, Savva R and Wernisch L (2004). Solving the riddle
#'   of codon usage preferences. Nucleic Acids Research 32, 5036-5044.
#' @family extended codon indices
#' @export
#' @examples
#' aa <- geneticCode()
#' w <- setNames(rep(1, sum(aa!="*")), names(aa)[aa!="*"])
#' w["GCT"] <- 0.25
#' get_tAI("GCTGCC", w)
get_tAI <- function(x,weights,code=NULL) {
    m <- .test_counts(x,code)$m
    if(is.data.frame(weights)) weights <- stats::setNames(weights[["w"]],weights[["codon"]])
    w <- .align_measure(weights,colnames(m))
    if(any(w<=0 | w>1)) stop("Expected positive relative weights at most one.")
    stats::setNames(exp(drop(m %*% log(w))/rowSums(m)),rownames(m))
}

#' Estimate codon stabilization coefficients and gene means
#'
#' @inheritParams get_GC4d
#' @param half_life Positive mRNA half-lives named by gene, at least three genes.
#' @param method One of pearson, spearman or kendall.
#' @return List with codon correlations (CSC) and per-gene count-weighted means
#'   (CSCg). A gene using a constant-frequency codon has undefined CSCg.
#' @details Each coefficient correlates a sense codon's within-gene fraction
#'   with half-life across genes. In-sample correlations are descriptive.
#' @family extended codon indices
#' @export
#' @examples
#' codonStability(c(a="GCTGCT",b="GCCGCT",c="GCCGCC"), c(a=1,b=2,c=3))
codonStability <- function(x,half_life,code=NULL,method="pearson") {
    m <- .test_counts(x,code)$m
    y <- .align_measure(half_life,rownames(m))
    if(any(y<=0)||length(y)<3||stats::sd(y)==0) stop("Need at least three positive, variable half-lives.")
    method <- match.arg(method,c("pearson","spearman","kendall"))
    s <- apply(m/rowSums(m),2,function(z) if(stats::sd(z)==0) NA_real_ else stats::cor(y,z,method=method))
    g <- apply(m,1,function(v) stats::weighted.mean(s[v>0],v[v>0]))
    list(CSC=s,CSCg=g)
}
