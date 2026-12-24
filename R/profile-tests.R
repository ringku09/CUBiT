#' Test a GC12 versus GC3 slope with optional phylogenetic covariance
#'
#' @details neutralityTest uses a two-sided slope t-test with ordinary least squares
#'   or Brownian phylogenetic generalized least squares with fixed covariance.
#'   Slopes are associations.
#' @param x Coding sequences, a cubit analysis or a table with GC3 and GC12.
#' @param slope Null slope of GC12 on GC3.
#' @param tree Optional rooted ape phylo with branch lengths, positive definite
#'   Brownian covariance and tips matching the id column exactly.
#' @return A row with regression method, slope estimate, uncertainty and p-value.
#' @seealso \code{\link{plotNeutrality}}, \code{\link{get_neutral}}
#' @family profile tests
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' neutralityTest(dna)
neutralityTest <- function(x,slope=0,tree=NULL) {
    if(is.character(x)) x <- composition(x)
    if(is.list(x) && !is.null(x$summary)) x <- x$summary
    if(!is.data.frame(x) || !all(c("GC3","GC12") %in% names(x)) ||
       nrow(x)<3 || !is.numeric(x$GC3) || !is.numeric(x$GC12) ||
       any(!is.finite(c(x$GC3,x$GC12))) || length(unique(x$GC3))<2 ||
       length(unique(x$GC12))<2 || length(slope)!=1 || !is.numeric(slope) || !is.finite(slope))
        stop("Need a finite null slope and at least three complete observations with variable GC3 and GC12.")
    X <- cbind(1,x$GC3)
    y <- x$GC12
    if(!is.null(tree)) {
        if(!requireNamespace("ape",quietly=TRUE)) stop("Install ape for phylogenetic regression.")
        id <- as.character(x$id)
        if(!inherits(tree,"phylo") || is.null(tree$edge.length) ||
           any(!is.finite(tree$edge.length) | tree$edge.length<0) ||
           anyDuplicated(tree$tip.label) || anyDuplicated(id) || !setequal(id,tree$tip.label) ||
           !ape::is.rooted(tree)) stop("Need a rooted tree with branch lengths matching unique id values.")
        V <- ape::vcv.phylo(tree)[id,id,drop=FALSE]
        L <- t(chol(V))
        X <- forwardsolve(L,X)
        y <- drop(forwardsolve(L,y))
    }
    fit <- stats::lm.fit(X,y)
    df <- length(y)-2
    rss <- sum(fit$residuals^2)
    total <- sum(stats::lm.fit(X[,1,drop=FALSE],y)$residuals^2)
    if(fit$rank<2 || rss<=.Machine$double.eps*total) stop("Singular or perfect fit.")
    se <- sqrt(rss/df*solve(crossprod(X))[2,2])
    b <- unname(fit$coefficients[2])
    t <- (b-slope)/se
    h <- stats::qt(.975,df)*se
    data.frame(method=if(is.null(tree)) "OLS" else "Brownian PGLS",n=length(y),
        intercept=unname(fit$coefficients[1]),slope=b,null=slope,se=se,lower=b-h,upper=b+h,
        R2=1-rss/total,statistic=t,df=df,p=2*stats::pt(-abs(t),df))
}

# In Euclidean CLR space the multivariate linear model and distance-based
# sums of squares are identical. Use explained SS for stable permutation ranks.
#' Fit a constrained profile model and permute sample labels
#' @noRd
.profile_fit <- function(y,X,block,B) {
    n <- nrow(y)
    q <- qr(X)
    df <- q$rank-1
    if(nrow(X)!=n || any(!is.finite(X)) || df<1 || q$rank!=ncol(X) || q$rank>=n)
        stop("Need a complete full-rank design with residual degrees of freedom.")
    if(!is.null(block)) {
        if(length(block)!=n || anyNA(block) ||
           !any(vapply(split(seq_len(n),block,drop=TRUE),function(i)
               nrow(unique(X[i,,drop=FALSE]))>1,TRUE))) stop("No exchangeable contrast within blocks.")
    }
    y <- scale(y,scale=FALSE)
    ss <- sum(y^2)
    if(ss<1e-24) stop("No profile variation.")
    explained <- function(i) sum(qr.fitted(q,y[i,,drop=FALSE])^2)/ss
    r <- min(1,explained(seq_len(n)))
    perm <- replicate(.test_B(B),explained(.shuffle(n,block)))
    data.frame(n=n,df=df,residual_df=n-q$rank,R2=r,statistic=(n-q$rank)*r/(df*(1-r)),
               B=B,p=.mc_tail(perm,r))
}

#' Test global redundancy analysis of CLR profiles against predictors
#'
#' @details cubProfileTest uses one-way permanova in Euclidean CLR space, or
#'   dispersion (at least three replicates per group), a label permutation screen
#'   using between-group sums of squares of mean distances to refitted centroids
#'   with square root of n/(n-1) correction. This screen assumes exchangeable
#'   profiles under the null. \code{cubRdaTest} tests all predictors jointly using
#'   CLR redundancy analysis. Both pseudo-F tests rank permutations by equivalent
#'   explained variance. Blocks restrict permutations only. \code{cubMantelTest}
#'   uses absolute pearson, spearman or kendall correlation of lower triangles,
#'   permuting sample labels jointly on rows and columns. Randomization p-values
#'   include the observed statistic. Assess exchangeability before inference.
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @param predictors Numeric vector or data frame of complete explanatory variables
#'   in sample order.
#' @param block Optional matched set identifier per row. Each set contains each
#'   group once. For RDA only, arbitrary exchangeability strata are permitted.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param pseudocount Value added before the centered log ratio (CLR)
#'   transformation.
#' @return A table of degrees of freedom, explained variance, pseudo-F statistic and permutation p-value.
#' @seealso \code{\link{plotRDA}}, \code{\link{plotRDAHeatmap}},
#'   \code{\link{get_rda}}
#' @family profile tests
#' @export
#' @examples
#' set.seed(12)
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' cubRdaTest(m, data.frame(site = rep(1:2, 4)), B = 99)
cubRdaTest <- function(x,predictors,block=NULL,B=1999L,pseudocount=0.5) {
    y <- clrTransform(x,pseudocount)
    if(is.null(dim(predictors))) predictors <- data.frame(value=predictors)
    d <- as.data.frame(predictors)
    if(nrow(d)!=nrow(y) || anyNA(d)) stop("Supply complete predictors in sample order.")
    X <- stats::model.matrix(~.,d)
    .profile_fit(y,X,block,B)
}

#' Compare whole CLR profiles or screen for differences in dispersion
#'
#' @details cubProfileTest uses one-way permanova in Euclidean CLR space, or
#'   dispersion (at least three replicates per group), a label permutation screen
#'   using between-group sums of squares of mean distances to refitted centroids
#'   with square root of n/(n-1) correction. This screen assumes exchangeable
#'   profiles under the null. \code{cubRdaTest} tests all predictors jointly using
#'   CLR redundancy analysis. Both pseudo-F tests rank permutations by equivalent
#'   explained variance. Blocks restrict permutations only. \code{cubMantelTest}
#'   uses absolute pearson, spearman or kendall correlation of lower triangles,
#'   permuting sample labels jointly on rows and columns. Randomization p-values
#'   include the observed statistic. Assess exchangeability before inference.
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @param group Group labels in sample order. Factor levels determine contrast
#'   order. At least two replicates per group.
#' @param method Use "permanova" or "dispersion".
#' @param block Optional matched set identifier per row. Each set contains each
#'   group once. For RDA only, arbitrary exchangeability strata are permitted.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param pseudocount Value added before the centered log ratio (CLR)
#'   transformation.
#' @return A table with the test method, sample count, statistic and permutation p-value.
#' @seealso \code{\link{neutralityTest}}, \code{\link{cubRdaTest}},
#'   \code{\link{cubMantelTest}}
#' @family profile tests
#' @export
#' @examples
#' set.seed(12)
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' g <- rep(c("low", "high"), each = 4)
#' cubProfileTest(m, g, B = 99)
cubProfileTest <- function(x,group,method="permanova",block=NULL,B=1999L,pseudocount=0.5) {
    method <- match.arg(method,c("permanova","dispersion"))
    y <- clrTransform(x,pseudocount)
    n <- nrow(y)
    g <- .design(group,n,block)
    if(method=="permanova")
        return(data.frame(method=method,.profile_fit(y,stats::model.matrix(~g),block,B)))
    if(any(table(g)<3)) stop("Dispersion requires at least three samples per group.")
    distance_gap <- function(z) {
        d <- numeric(n)
        for(i in split(seq_len(n),z)) {
            d[i] <- sqrt(rowSums(scale(y[i,,drop=FALSE],scale=FALSE)^2)*length(i)/(length(i)-1))
        }
        sum(as.numeric(table(z))*(tapply(d,z,mean)-mean(d))^2)
    }
    obs <- distance_gap(g)
    sim <- replicate(.test_B(B),distance_gap(g[.shuffle(n,block)]))
    data.frame(method=method,n=n,statistic=obs,B=B,p=.mc_tail(sim,obs))
}

#' Test association of two labelled distance matrices by permutations
#'
#' @details cubProfileTest uses one-way permanova in Euclidean CLR space, or
#'   dispersion (at least three replicates per group), a label permutation screen
#'   using between-group sums of squares of mean distances to refitted centroids
#'   with square root of n/(n-1) correction. This screen assumes exchangeable
#'   profiles under the null. \code{cubRdaTest} tests all predictors jointly using
#'   CLR redundancy analysis. Both pseudo-F tests rank permutations by equivalent
#'   explained variance. Blocks restrict permutations only. \code{cubMantelTest}
#'   uses absolute pearson, spearman or kendall correlation of lower triangles,
#'   permuting sample labels jointly on rows and columns. Randomization p-values
#'   include the observed statistic. Assess exchangeability before inference.
#' @param x A labelled distance matrix or dist object.
#' @param y Second distance matrix with the same sample labels.
#' @param method One of "spearman", "pearson" or "kendall".
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @return One row with method, sample count, correlation, permutations and p-value.
#' @seealso \code{\link{neutralityTest}}, \code{\link{cubRdaTest}},
#'   \code{\link{cubProfileTest}}
#' @family profile tests
#' @export
#' @examples
#' set.seed(12)
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' cubMantelTest(dist(m), aitchison(m), B = 99)
cubMantelTest <- function(x,y,method="pearson",B=1999L) {
    method <- match.arg(method,c("pearson","spearman","kendall"))
    distance <- function(z) {
        m <- .num(z)
        if(nrow(m)<3 || !isSymmetric(unname(m)) || any(!is.finite(m)) ||
           any(m<0) || any(diag(m)!=0) || is.null(rownames(m)) ||
           anyNA(rownames(m)) || anyDuplicated(rownames(m)) ||
           !identical(rownames(m),colnames(m)) || stats::sd(m[lower.tri(m)])==0)
            stop("Need nonconstant symmetric distance matrices with matching unique labels and zero diagonals.")
        m
    }
    a <- distance(x)
    b <- distance(y)
    id <- rownames(a)
    if(!setequal(id,rownames(b))) stop("Distance labels differ.")
    b <- b[id,id]
    sel <- lower.tri(a)
    stat <- function(i) stats::cor(a[sel],b[i,i][sel],method=method)
    obs <- stat(seq_along(id))
    sim <- replicate(.test_B(B),stat(sample.int(length(id))))
    data.frame(method=method,n=length(id),estimate=obs,B=B,p=.mc_tail(abs(sim),abs(obs)))
}
