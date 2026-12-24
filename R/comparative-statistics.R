# Rows are independent samples. For linked genes first aggregate by replicate.
#' Coerce rectangular numeric inputs for multivariate analysis
#' @noRd
.num <- function(x) {
    x <- as.matrix(x)
    if(!is.numeric(x)||!nrow(x)||!ncol(x)) stop("Supply a nonempty numeric matrix.")
    if(is.null(colnames(x))) colnames(x) <- paste0("v",seq_len(ncol(x)))
    x
}
#' Center log-transformed counts within each sample
#'
#' @details Add a pseudocount before taking logs. Each centered log ratio subtracts
#'   the row mean of log abundances.
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @param pseudocount Amount added to every count before log transformation.
#' @return A matrix of log counts centered within each row.
#' @references Aitchison J (1986). The Statistical Analysis of Compositional Data.
#'   Chapman and Hall.
#' @seealso \code{\link{codonPCA}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{plotPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' clrTransform(m)
clrTransform <- function(x,pseudocount=0.5) {
    x <- .num(x)
    if(any(!is.finite(x))||any(x<0)||any(rowSums(x)==0)||length(pseudocount)!=1||
       !is.finite(pseudocount)||pseudocount<0||any(x+pseudocount<=0)) stop("Invalid counts or pseudocount.")
    a <- log(x+pseudocount)
    a-rowMeans(a)
}
#' Map compositions to orthonormal log-ratio coordinates
#'
#' @details Add a pseudocount before taking logs. Each centered log ratio subtracts
#'   the row mean of log abundances.
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @param pseudocount Amount added to every count before log transformation.
#' @return A matrix of orthonormal log-ratio coordinates with one fewer column.
#' @references Aitchison J (1986). The Statistical Analysis of Compositional Data.
#'   Chapman and Hall.
#' @seealso \code{\link{codonPCA}}, \code{\link{clrTransform}},
#'   \code{\link{aitchison}}, \code{\link{plotPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' ilrTransform(m)
ilrTransform <- function(x,pseudocount=0.5) {
    a <- clrTransform(x,pseudocount)
    if(ncol(a)<2) stop("Need at least two columns.")
    a %*% qr.Q(qr(stats::contr.helmert(ncol(a))))
}
#' Compute Euclidean distances between centered log ratios
#'
#' @details Add a pseudocount before taking logs. Each centered log ratio subtracts
#'   the row mean of log abundances.
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @param pseudocount Amount added to every count before log transformation.
#' @return A dist object containing distances between samples.
#' @references Aitchison J (1986). The Statistical Analysis of Compositional Data.
#'   Chapman and Hall.
#' @seealso \code{\link{codonPCA}}, \code{\link{clrTransform}},
#'   \code{\link{ilrTransform}}, \code{\link{plotPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' aitchison(m)
aitchison <- function(x,pseudocount=0.5) stats::dist(clrTransform(x,pseudocount))
#' Run PCA on centered log ratios
#'
#' @details Add a pseudocount before taking logs. Each centered log ratio subtracts
#'   the row mean of log abundances.
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @param pseudocount Amount added to every count before log transformation.
#' @return A prcomp object fitted to centered log ratios.
#' @references Aitchison J (1986). The Statistical Analysis of Compositional Data.
#'   Chapman and Hall.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{plotPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' codonPCA(m)
codonPCA <- function(x,pseudocount=0.5) stats::prcomp(clrTransform(x,pseudocount),scale.=FALSE)
#' Compute correspondence scores and inertia from counts
#'
#' @param x Nonnegative numeric matrix with samples in rows and codons or features
#'   in columns.
#' @return A list with row and column scores and axis inertia.
#' @seealso \code{\link{plotCOA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' codonCOA(m)
codonCOA <- function(x) {
    a <- .num(x)
    if(any(!is.finite(a))||any(a<0)||any(rowSums(a)==0)) stop("Use nonnegative counts with positive row totals.")
    a <- a[,colSums(a)>0,drop=FALSE]
    if(min(dim(a))<2) stop("Need two nonempty rows and columns.")
    p <- a/sum(a)
    r <- rowSums(p)
    c <- colSums(p)
    e <- outer(r,c)
    z <- svd((p-e)/sqrt(e))
    k <- seq_len(min(dim(a))-1)
    scores <- function(mat,mass) {
        m <- sweep(mat[,k,drop=FALSE],2,z$d[k],"*")/sqrt(mass)
        rownames(m) <- names(mass)
        m
    }
    list(rows=scores(z$u,r),columns=scores(z$v,c),inertia=z$d[k]^2)
}
#' Compare two independent groups using rank tests and BH correction
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param group Two independent groups in row order.
#' @return A table of rank comparisons and adjusted p-values by feature.
#' @seealso \code{\link{compareCUB}}, \code{\link{cubGroupTest}},
#'   \code{\link{cubPostHoc}}, \code{\link{differentialCodonTest}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' g <- rep(c("low", "high"), each = 4)
#' compareGroups(m, g)
compareGroups <- function(x,group) {
    x <- .num(x)
    g <- droplevels(factor(group))
    if(anyNA(g)||length(g)!=nrow(x)||nlevels(g)!=2) stop("Two independent groups required.")
    m <- t(apply(x,2,function(z) {
        a <- z[g==levels(g)[1]&is.finite(z)]
        b <- z[g==levels(g)[2]&is.finite(z)]
        p <- if(min(length(a),length(b))<2||length(unique(c(a,b)))<2)
            NA_real_ else stats::wilcox.test(a,b,exact=FALSE)$p.value
        c(n1=length(a),n2=length(b),medianDifference=stats::median(b)-stats::median(a),p=p)
    }))
    data.frame(feature=colnames(x),first=levels(g)[1],second=levels(g)[2],m,
               adjusted=stats::p.adjust(m[,"p"],"BH"),row.names=NULL)
}
#' Compare numeric columns using pairwise correlations
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param method One of "spearman", "pearson" or "kendall".
#' @return A pairwise correlation matrix.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{codonPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' concordance(m)
concordance <- function(x,method=c("spearman","kendall","pearson")) {
    stats::cor(.num(x),method=match.arg(method),use="pairwise.complete.obs")
}
#' Bootstrap pairwise Spearman correlations across independent rows
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param B Number of bootstrap samples of independent rows.
#' @return Pairwise correlations with sample sizes and bootstrap limits.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{codonPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' set.seed(2)
#' indexStability(m, B = 99)
indexStability <- function(x,B=500L) {
    a <- .num(x)
    if(nrow(a)<3||ncol(a)<2||B<2||B!=floor(B)) stop("Need three samples, two indices and two resamples.")
    pairs <- utils::combn(ncol(a),2)
    do.call(rbind,lapply(seq_len(ncol(pairs)),function(i){
        v <- a[,pairs[,i],drop=FALSE]
        v <- v[stats::complete.cases(v),,drop=FALSE]
        rho <- function(m) if(nrow(m)<3 || any(apply(m,2,stats::sd)==0)) NA_real_ else
            stats::cor(m[,1],m[,2],method="spearman")
        b <- replicate(B,rho(v[sample.int(nrow(v),replace=TRUE),,drop=FALSE]))
        q <- stats::quantile(b,c(.025,.975),na.rm=TRUE,names=FALSE)
        data.frame(first=colnames(v)[1],second=colnames(v)[2],n=nrow(v),rho=rho(v),
                   lower=q[1],upper=q[2],valid=sum(is.finite(b)))
    }))
}
#' List edges meeting an absolute Spearman threshold
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param threshold Minimum absolute Spearman correlation for an edge.
#' @return An edge table with from, to and rho columns.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{codonPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' codonNetwork(m)
codonNetwork <- function(x,threshold=0.7) {
    r <- concordance(x)
    i <- which(upper.tri(r)&abs(r)>=threshold,arr.ind=TRUE)
    data.frame(from=rownames(r)[i[,1]],to=colnames(r)[i[,2]],rho=r[i])
}
#' Estimate minor allele frequency from diploid dosages
#'
#' @param genodata Diploid dosage vector or matrix with variants in columns.
#' @return Minor allele frequency for each variant.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{codonPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' compute_MAF(c(0, 1, 1, 2))
compute_MAF <- function(genodata) {
    m <- if(is.null(dim(genodata))) matrix(genodata,ncol=1) else .num(genodata)
    if(!all(m[!is.na(m)] %in% 0:2)) stop("Expected diploid dosages 0, 1 or 2.")
    p <- colMeans(m,na.rm=TRUE)/2
    p[is.nan(p)] <- NA_real_
    pmin(p,1-p)
}
#' Return the proportion of mismatched vector elements
#'
#' @param x First vector of aligned elements.
#' @param y Second equal-length vector.
#' @return Fraction of elements that differ.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{codonPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' hamming_distance(c("A", "C"), c("A", "G"))
hamming_distance <- function(x,y) {
    if(!length(x)||length(x)!=length(y)) stop("Expected equal length vectors.")
    mean(x!=y)
}
#' Summarize constrained variation using regression and ordination
#'
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param predictors Numeric predictor matrix in matching row order.
#' @return A list with the ordination of fitted values, R2 and predictor rank.
#' @seealso \code{\link{plotRDA}}, \code{\link{plotRDAHeatmap}},
#'   \code{\link{cubRdaTest}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' get_rda(m, m[, 1, drop = FALSE])
get_rda <- function(x,predictors) {
    a <- .num(x)
    b <- .num(predictors)
    if(nrow(a)!=nrow(b)||nrow(a)<3||any(!is.finite(c(a,b)))) stop("Use complete matched observations.")
    z <- scale(a,scale=FALSE)
    fit <- stats::lm.fit(cbind(1,b),z)
    if(fit$df.residual<1 || sum(z^2)==0) stop("No residual degrees of freedom or no variation.")
    list(ordination=stats::prcomp(fit$fitted.values),R2=sum(fit$fitted.values^2)/sum(z^2),rank=fit$rank-1)
}
#' Convert a table to a matrix using its first column as row names
#'
#' @param x Table with unique identifiers in column one.
#' @return A matrix without the identifier column.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{codonPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' df2matrix(data.frame(id = letters[1:8], m))
df2matrix <- function(x) {
    a <- as.matrix(x[,-1,drop=FALSE])
    rownames(a) <- as.character(x[[1]])
    a
}
#' Count exact matches in a vector
#'
#' @param val Value to match.
#' @param arr Vector to search.
#' @return Number of exact matches.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{codonPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' arr_count("GCT", c("GCT", "GCC", "GCT"))
arr_count <- function(val,arr) sum(arr==val)
#' Locate matches after trimming whitespace
#'
#' @param val Value to match.
#' @param arr Vector to search.
#' @return Integer positions of matches.
#' @seealso \code{\link{clrTransform}}, \code{\link{ilrTransform}},
#'   \code{\link{aitchison}}, \code{\link{codonPCA}}
#' @family comparative statistics
#' @export
#' @examples
#' arr_counts("GCT", c(" GCT", "GCC", "GCT"))
arr_counts <- function(val,arr) which(trimws(arr)==trimws(val))
