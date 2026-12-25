#' Calculate the codon bias index for a supplied set of preferred codons
#'
#' @inheritParams get_GC4d
#' @param optimal Unique preferred DNA triplets from an independent reference.
#' @details CBI = (O - E)/(N - E). For each family with k alternatives and
#'   0 < m < k preferred codons, include all n observations in N, add n*m/k
#'   to E and count the preferred observations in O. Unrepresented reference
#'   families and families without a choice between classes are excluded.
#'   This convention allows multiple preferred alternatives. Negative values
#'   indicate usage below the equal-synonym expectation.
#' @return Named numeric vector with NA for no informative observations.
#' @seealso \code{\link{get_Fop}}
#' @export
#' @examples
#' get_CBI(c(a="GCTGCTGCC",b="GCC"), "GCT")
get_CBI <- function(x,optimal,code=NULL) {
    a <- .test_counts(x,code)
    m <- a$m
    if(!is.character(optimal)||!length(optimal)||anyDuplicated(optimal)||
        !all(optimal %in% colnames(m)[unlist(a$fam,use.names=FALSE)]))
        stop("Use unique sense codons from multi-codon families.")
    n <- e <- o <- stats::setNames(numeric(nrow(m)),rownames(m))
    for(j in a$fam) {
        hit <- colnames(m)[j] %in% optimal
        if(!any(hit)||all(hit)) next
        totals <- rowSums(m[,j,drop=FALSE])
        n <- n+totals
        e <- e+totals*mean(hit)
        o <- o+rowSums(m[,j[hit],drop=FALSE])
    }
    .ratio(o-e,n-e)
}

#' Cluster complete codon count profiles using Aitchison distance
#'
#' @inheritParams get_GC4d
#' @param k Integer number of groups between two and the sample count.
#' @param pseudocount Amount added to counts before centered log ratios.
#' @param method Linkage method for hierarchical clustering.
#' @return List containing the distance, hclust tree and named group assignments.
#' @details Count profiles can reflect amino acid composition as well as
#'   synonymous preferences. Groups are exploratory.
#' @export
#' @examples
#' clusterCodons(c(a="GCTGCT",b="GCTGCC",c="TTTTTC"))$group
clusterCodons <- function(x,k=2L,code=NULL,pseudocount=0.5,
                          method=c("average","complete","ward.D2","single")) {
    m <- .test_counts(x,code)$m
    if(!is.numeric(k)||length(k)!=1L||!is.finite(k)||k<2||k!=floor(k)||k>nrow(m))
        stop("Choose 2 to the number of samples for k.")
    d <- aitchison(m,pseudocount)
    tree <- stats::hclust(d,method=match.arg(method))
    list(distance=d,tree=tree,group=stats::cutree(tree,k))
}

#' Bootstrap the mean of an index over independent sampling units
#'
#' @param x Numeric index values, for example GC3 or ENC. Nonfinite values are omitted.
#' @param unit Optional independent unit IDs aligned to x. Repeated measurements
#'   are averaged within each unit before resampling, with equal weight per unit.
#' @param B Number of bootstrap replicates, at least 100.
#' @param conf Confidence level between zero and one.
#' @return One-row data frame reporting observations used, exclusions, independent
#'   units, mean, bootstrap standard error and percentile interval.
#' @details Set the R random seed for reproducibility. This assumes independent
#'   exchangeable units. It does not adjust for phylogenetic covariance.
#' @export
#' @examples
#' set.seed(12)
#' bootstrapCUB(c(0.35,0.4,0.5,0.45),B=199)
bootstrapCUB <- function(x,unit=NULL,B=1999L,conf=0.95) {
    if(!is.numeric(x)||!is.null(dim(x))||!length(x)) stop("Supply a numeric vector.")
    if(is.null(unit)) unit <- seq_along(x)
    if(!is.atomic(unit)||!is.null(dim(unit))||length(unit)!=length(x)||anyNA(unit)||
       any(!nzchar(trimws(as.character(unit))))) stop("Supply one unit ID per observation.")
    if(!is.numeric(B)||length(B)!=1||!is.finite(B)||B<100||B!=floor(B)||
       !is.numeric(conf)||length(conf)!=1||!is.finite(conf)||conf<=0||conf>=1)
        stop("Use integer B >= 100 and 0 < conf < 1.")
    ok <- is.finite(x)
    y <- vapply(split(x[ok],as.character(unit[ok])),mean,numeric(1))
    n <- length(y)
    if(n<2) stop("Need at least two independent units with finite values.")
    z <- replicate(B,mean(y[sample.int(n,n,replace=TRUE)]))
    ci <- stats::quantile(z,c((1-conf)/2,(1+conf)/2),names=FALSE)
    data.frame(used=sum(ok),excluded=sum(!ok),units=n,estimate=mean(y),
               se=stats::sd(z),lower=ci[1],upper=ci[2],conf=conf,B=B)
}
