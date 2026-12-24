#' Prepare numeric features for univariate tests
#' @noRd
.features_test <- function(x) {
    if(is.numeric(x) && is.null(dim(x))) x <- matrix(x,ncol=1,dimnames=list(names(x),"value"))
    m <- .num(x)
    if(anyDuplicated(colnames(m))) stop("Use unique feature names.")
    m
}
#' Check group membership and matched blocks
#' @noRd
.design <- function(group,n,block=NULL) {
    if(length(group)!=n || anyNA(group)) stop("One group per sample is required.")
    g <- droplevels(as.factor(group))
    if(nlevels(g)<2 || any(table(g)<2)) stop("Need two or more groups with at least two samples each.")
    if(!is.null(block)) {
        if(length(block)!=n || anyNA(block) || any(table(droplevels(as.factor(block)),g)!=1))
            stop("Each block must have one observation per group.")
    }
    g
}
#' Generate permutations within exchangeable sets
#' @noRd
.shuffle <- function(n,block) {
    if(is.null(block)) return(sample.int(n))
    ix <- seq_len(n)
    for(j in split(ix,block,drop=TRUE)) ix[j] <- j[sample.int(length(j))]
    ix
}

#' Test one feature across groups
#' @noRd
.group_one <- function(y,g,block,method,B) {
    k <- nlevels(g)
    paired <- !is.null(block)
    ok <- is.finite(y)
    if(paired) ok <- !block %in% block[!ok]
    g <- g[ok]
    y <- y[ok]
    if(paired) block <- droplevels(as.factor(block[ok]))
    ans <- data.frame(n=length(y),statistic=NA_real_,p=NA_real_,estimate=NA_real_,
                      lower=NA_real_,upper=NA_real_,effect=NA_real_,effect_type=NA_character_,
                      status="insufficient")
    if(any(table(g)<2) || length(unique(y))<2) return(ans)
    split_y <- split(y,g)
    if(paired) split_y <- lapply(levels(g),function(v) y[g==v][order(block[g==v])])
    if(k==2) {
        a <- split_y[[1]]
        b <- split_y[[2]]
        ans$estimate <- mean(b)-mean(a)
    }
    if(method=="permutation") {
        stat <- function(z) {
            if(k==2) return(as.numeric(abs(diff(tapply(y,z,mean)))))
            sum(as.numeric(table(z))*(tapply(y,z,mean)-mean(y))^2)
        }
        ans$statistic <- unname(stat(g))
        ans$p <- .mc_tail(replicate(B,stat(g[.shuffle(length(g),block)])),ans$statistic)
        ans$effect <- if(k==2) ans$estimate else ans$statistic/sum((y-mean(y))^2)
        ans$effect_type <- if(k==2) "mean difference" else "eta squared"
    } else if(method %in% c("welch","student","paired_t")) {
        t <- tryCatch(stats::t.test(b,a,paired=paired,var.equal=method=="student"),
                      error=function(e) NULL)
        if(is.null(t)) return(ans)
        ans$statistic <- unname(t$statistic)
        ans$p <- t$p.value
        ans$lower <- t$conf.int[1]
        ans$upper <- t$conf.int[2]
        ans$effect <- ans$estimate
        ans$effect_type <- "mean difference"
    } else if(method %in% c("wilcoxon","signed_rank")) {
        d <- if(paired) b-a else c(b,a)
        if(paired && all(d==0)) return(ans)
        exact <- max(length(a),length(b))<50 && !anyDuplicated(if(paired) abs(d) else d) &&
                 (!paired || !any(d==0))
        t <- stats::wilcox.test(b,a,paired=paired,exact=exact)
        ans$statistic <- unname(t$statistic)
        ans$p <- t$p.value
        ans$estimate <- if(paired) stats::median(d) else stats::median(b)-stats::median(a)
        den <- if(paired) sum(d!=0)*(sum(d!=0)+1)/2 else length(a)*length(b)
        ans$effect <- 2*ans$statistic/den-1
        ans$effect_type <- "rank biserial"
        ans$status <- if(exact) "exact" else "normal approximation"
    } else if(method=="friedman") {
        t <- stats::friedman.test(y,g,block)
        ans$statistic <- unname(t$statistic)
        ans$p <- t$p.value
        ans$effect <- ans$statistic/(nlevels(block)*(k-1))
        ans$effect_type <- "Kendall W"
    } else if(method=="kruskal") {
        t <- stats::kruskal.test(y,g)
        ans$statistic <- unname(t$statistic)
        ans$p <- t$p.value
        ans$effect <- ans$statistic/(length(y)-1)
        ans$effect_type <- "rank epsilon squared"
    } else {
        if(method=="welch_anova" && any(vapply(split_y,stats::var,0)==0)) return(ans)
        t <- stats::oneway.test(y~g,var.equal=method=="anova")
        ans$statistic <- unname(t$statistic)
        ans$p <- t$p.value
        ans$effect <- sum(as.numeric(table(g))*(tapply(y,g,mean)-mean(y))^2)/sum((y-mean(y))^2)
        ans$effect_type <- "eta squared"
    }
    if(!is.finite(ans$p)) {
        ans$p <- NA_real_
        ans$status <- "undefined"
    } else if(ans$status=="insufficient") ans$status <- "ok"
    ans
}

#' Compare numeric indices between independent or matched groups
#'
#' @aliases cubTests
#' @details cubGroupTest supports wilcoxon, welch and student for two independent
#'   groups, kruskal, anova and welch_anova for two or more. With complete matched
#'   blocks use paired_t or signed_rank for two groups or friedman for two or more.
#'   Auto selects rank tests. Permutation uses absolute mean difference or
#'   between-group sum of squares, shuffling within blocks if supplied. Nonfinite
#'   entries remove individual samples or entire matched sets per feature. Two-group
#'   estimates are second minus first in factor order, using means, medians for rank
#'   tests, or median paired differences for signed ranks. Rank tests concern
#'   distributions or symmetric differences. \code{cubPostHoc} repeats two-group
#'   tests with joint adjustment across all contrasts and features.
#'   \code{differentialCodonTest} uses synonymous proportions per sample, treating
#'   absent families as missing.
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param group Group labels in sample order. Factor levels determine contrast
#'   order. At least two replicates per group.
#' @param method Choose "auto" for rank tests or specify a test from the details.
#' @param block Optional matched set identifier per row. Each set contains each
#'   group once. For RDA only, arbitrary exchangeability strata are permitted.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{compareCUB}}, \code{\link{cubPostHoc}},
#'   \code{\link{differentialCodonTest}}, \code{\link{cubDiagnostics}}
#' @family group comparisons
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' g <- rep(c("low", "high"), each = 4)
#' cubGroupTest(m, g)
cubGroupTest <- function(x,group,method="auto",block=NULL,B=1999L,adjust="BH") {
    m <- .features_test(x)
    g <- .design(group,nrow(m),block)
    B <- .test_B(B)
    k <- nlevels(g)
    if(method=="auto") method <- if(is.null(block)) {
        if(k==2) "wilcoxon" else "kruskal"
    } else if(k==2) "signed_rank" else "friedman"
    allowed <- if(is.null(block)) c("permutation","anova","welch_anova","kruskal",
        if(k==2) c("welch","student","wilcoxon")) else
        c("permutation","friedman",if(k==2) c("paired_t","signed_rank"))
    if(!method %in% allowed) stop("Incompatible design. Choose one of: ",paste(allowed,collapse=", "))
    .adjust_tests(lapply(seq_len(ncol(m)),function(j)
        data.frame(feature=colnames(m)[j],groups=paste(levels(g),collapse=" / "),method=method,
                   .group_one(m[,j],g,block,method,B))),adjust)
}

#' Test all pairwise contrasts with joint multiplicity correction
#'
#' @details cubGroupTest supports wilcoxon, welch and student for two independent
#'   groups, kruskal, anova and welch_anova for two or more. With complete matched
#'   blocks use paired_t or signed_rank for two groups or friedman for two or more.
#'   Auto selects rank tests. Permutation uses absolute mean difference or
#'   between-group sum of squares, shuffling within blocks if supplied. Nonfinite
#'   entries remove individual samples or entire matched sets per feature. Two-group
#'   estimates are second minus first in factor order, using means, medians for rank
#'   tests, or median paired differences for signed ranks. Rank tests concern
#'   distributions or symmetric differences. \code{cubPostHoc} repeats two-group
#'   tests with joint adjustment across all contrasts and features.
#'   \code{differentialCodonTest} uses synonymous proportions per sample, treating
#'   absent families as missing.
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param group Group labels in sample order. Factor levels determine contrast
#'   order. At least two replicates per group.
#' @param method Choose "auto" for rank tests or specify a test from the details.
#' @param block Optional matched set identifier per row. Each set contains each
#'   group once. For RDA only, arbitrary exchangeability strata are permitted.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{compareCUB}}, \code{\link{cubGroupTest}},
#'   \code{\link{differentialCodonTest}}, \code{\link{cubDiagnostics}}
#' @family group comparisons
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' g <- rep(c("low", "high"), each = 4)
#' cubPostHoc(m, g)
cubPostHoc <- function(x,group,method="auto",block=NULL,B=1999L,adjust="holm") {
    m <- .features_test(x)
    g <- .design(group,nrow(m),block)
    .adjust_tests(lapply(utils::combn(levels(g),2,simplify=FALSE),function(pair) {
        i <- g %in% pair
        cubGroupTest(m[i,,drop=FALSE],droplevels(g[i]),method,
                     if(!is.null(block)) block[i],B,"none")
    }),adjust)
}

#' Compare sample-level synonymous proportions across groups
#'
#' @details cubGroupTest supports wilcoxon, welch and student for two independent
#'   groups, kruskal, anova and welch_anova for two or more. With complete matched
#'   blocks use paired_t or signed_rank for two groups or friedman for two or more.
#'   Auto selects rank tests. Permutation uses absolute mean difference or
#'   between-group sum of squares, shuffling within blocks if supplied. Nonfinite
#'   entries remove individual samples or entire matched sets per feature. Two-group
#'   estimates are second minus first in factor order, using means, medians for rank
#'   tests, or median paired differences for signed ranks. Rank tests concern
#'   distributions or symmetric differences. \code{cubPostHoc} repeats two-group
#'   tests with joint adjustment across all contrasts and features.
#'   \code{differentialCodonTest} uses synonymous proportions per sample, treating
#'   absent families as missing.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param group Group labels in sample order. Factor levels determine contrast
#'   order. At least two replicates per group.
#' @param code Table ID or named map accepted by geneticCode(). Defaults to the analysis code or 1.
#' @param method Choose "auto" for rank tests or specify a test from the details.
#' @param block Optional matched set identifier per row. Each set contains each
#'   group once. For RDA only, arbitrary exchangeability strata are permitted.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{compareCUB}}, \code{\link{cubGroupTest}},
#'   \code{\link{cubPostHoc}}, \code{\link{cubDiagnostics}}
#' @family group comparisons
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' g <- rep(c("low", "high"), each = 4)
#' differentialCodonTest(dna, g, B = 99)
differentialCodonTest <- function(x,group,code=NULL,method="permutation",
                                  block=NULL,B=1999L,adjust="BH") {
    a <- .test_counts(x,code)
    freq <- a$m
    for(j in a$fam) {
        v <- a$m[,j,drop=FALSE]
        freq[,j] <- .ratio(v,rowSums(v))
    }
    sel <- unlist(a$fam,use.names=FALSE)
    d <- cubGroupTest(freq[,sel,drop=FALSE],group,method,block,B,adjust)
    data.frame(amino_acid=unname(geneticCode(a$code)[d$feature]),d)
}

#' Check normality and homogeneity of variances
#'
#' @details cubDiagnostics checks Shapiro-Wilk normality (3 to 5000 observations)
#'   and, with independent groups, Brown-Forsythe, Fligner-Killeen and Bartlett
#'   variance tests.
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param group Group labels in sample order. Factor levels determine contrast
#'   order. At least two replicates per group.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{compareCUB}}, \code{\link{cubGroupTest}},
#'   \code{\link{cubPostHoc}}, \code{\link{differentialCodonTest}}
#' @family group comparisons
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' g <- rep(c("low", "high"), each = 4)
#' cubDiagnostics(m, g)
cubDiagnostics <- function(x,group=NULL,adjust="BH") {
    m <- .features_test(x)
    if(!is.null(group)) g <- .design(group,nrow(m))
    rows <- list()
    for(j in seq_len(ncol(m))) {
        y <- m[,j]
        valid <- is.finite(y)
        y <- y[valid]
        labs <- if(is.null(group)) factor(rep("all",length(y)),levels="all") else g[valid]
        for(l in levels(labs)) {
            v <- y[labs==l]
            t <- if(length(v)>=3 && length(v)<=5000 && length(unique(v))>1) stats::shapiro.test(v)
            rows[[length(rows)+1L]] <- data.frame(feature=colnames(m)[j],group=l,n=length(v),
                method="Shapiro-Wilk",statistic=if(is.null(t)) NA_real_ else unname(t$statistic),
                p=if(is.null(t)) NA_real_ else t$p.value)
        }
        if(!is.null(group) && all(table(labs)>=2)) {
            residual <- abs(y-stats::ave(y,labs,FUN=stats::median))
            for(method in c("Brown-Forsythe","Fligner-Killeen","Bartlett")) {
                t <- if(length(unique(residual))<2 || (method=="Bartlett" &&
                         any(tapply(y,labs,stats::var)==0))) NULL else switch(method,
                    Bartlett=stats::bartlett.test(y,labs),
                    "Fligner-Killeen"=stats::fligner.test(y,labs),
                    stats::oneway.test(residual~labs,var.equal=TRUE))
                rows[[length(rows)+1L]] <- data.frame(feature=colnames(m)[j],group="all",
                    n=length(y),method=method,statistic=if(is.null(t)) NA_real_ else unname(t$statistic),
                    p=if(is.null(t)) NA_real_ else t$p.value)
            }
        }
    }
    .adjust_tests(rows,adjust)
}

#' Test pairwise linear or rank correlations between indices
#'
#' @details cubCorrelationTest uses pairwise finite values for pearson, spearman or
#'   kendall correlations.
#' @param x Numeric matrix or data frame with samples in rows and indices in
#'   columns.
#' @param method One of "spearman", "pearson" or "kendall".
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{cubGroupTest}}, \code{\link{cubPostHoc}},
#'   \code{\link{differentialCodonTest}}, \code{\link{cubDiagnostics}}
#' @family group comparisons
#' @export
#' @examples
#' m <- cbind(A = 1:8, B = 8:1, C = c(1:4, 4:1))
#' rownames(m) <- letters[1:8]
#' cubCorrelationTest(m)
cubCorrelationTest <- function(x,method="spearman",adjust="BH") {
    m <- .features_test(x)
    method <- match.arg(method,c("pearson","spearman","kendall"))
    if(ncol(m)<2) stop("Supply at least two numeric features.")
    .adjust_tests(lapply(utils::combn(ncol(m),2,simplify=FALSE),function(j) {
        v <- m[,j,drop=FALSE]
        v <- v[is.finite(v[,1]) & is.finite(v[,2]),,drop=FALSE]
        t <- if(nrow(v)>=3 && all(apply(v,2,stats::sd)>0)) {
            exact <- if(anyDuplicated(v[,1]) || anyDuplicated(v[,2])) FALSE else NULL
            stats::cor.test(v[,1],v[,2],method=method,exact=exact)
        }
        data.frame(first=colnames(v)[1],second=colnames(v)[2],method=method,n=nrow(v),
            estimate=if(is.null(t)) NA_real_ else unname(t$estimate),
            lower=if(is.null(t$conf.int)) NA_real_ else t$conf.int[1],
            upper=if(is.null(t$conf.int)) NA_real_ else t$conf.int[2],
            p=if(is.null(t)) NA_real_ else t$p.value)
    }),adjust)
}
