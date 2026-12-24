# All tests condition on the selected translation table. Raw counts, never RSCU.
#' Validate complete sense-codon count matrices against a translation table
#' @noRd
.test_counts <- function(x,code) {
    if(is.list(x) && !is.null(x$concatenated)) x <- x$concatenated
    if(is.list(x) && !is.data.frame(x) && !is.null(x$counts)) {
        if(is.null(code)) code <- x$code
        if(!is.null(x$code) && .different_code(code,x$code)) stop("Genetic code differs from the analysis.")
        x <- x$counts
    }
    if(is.null(code)) code <- 1L
    aa <- geneticCode(code)
    if(is.character(x)) x <- codonCounts(x,code)
    m <- .num(x)
    if(is.null(rownames(m))) rownames(m) <- paste0("sample",seq_len(nrow(m)))
    if(anyDuplicated(rownames(m)) || anyNA(rownames(m)) || any(!nzchar(rownames(m))) ||
       anyDuplicated(colnames(m)) || !setequal(colnames(m),names(aa)[aa!="*"]) ||
       any(!is.finite(m)) || any(m<0 | m!=floor(m)) || any(rowSums(m)==0))
        stop("Supply unique samples and nonnegative whole counts for every sense codon, including zeros.")
    m <- m[,names(aa)[aa!="*"],drop=FALSE]
    list(m=m,code=code,fam=Filter(function(j) length(j)>1,.families(m,code)))
}
#' Validate the Monte Carlo sample size
#' @noRd
.test_B <- function(B) {
    if(length(B)!=1L || !is.numeric(B) || !is.finite(B) || B<1 || B!=floor(B))
        stop("B must be a positive integer.")
    B
}
#' Combine test rows and adjust their p-values
#' @noRd
.adjust_tests <- function(rows,adjust) {
    d <- do.call(rbind,rows)
    rownames(d) <- NULL
    d$adjusted <- stats::p.adjust(d$p,method=match.arg(adjust,stats::p.adjust.methods))
    d
}
#' Align background weights to the sense codon columns
#' @noRd
.null_weights <- function(m,background) {
    if(is.null(background)) return(rep(1,ncol(m)))
    if(!is.numeric(background) || any(!is.finite(background)) || any(background<=0) ||
       anyDuplicated(names(background)) || !setequal(names(background),colnames(m)))
        stop("Supply fixed positive weights named for all sense codons.")
    unname(background[colnames(m)])
}
#' Compute the Pearson or likelihood-ratio discrepancy
#' @noRd
.discrepancy <- function(o,e,g) {
    if(!g) return(sum((o-e)^2/e))
    k <- o>0
    2*sum(o[k]*log(o[k]/e[k]))
}
#' Calculate a Monte Carlo tail probability including the observed statistic
#' @noRd
.mc_tail <- function(sim,obs) (1+sum(sim>=obs-1e-10*abs(obs)))/(length(sim)+1)

#' Test synonymous usage in each represented amino acid family
#'
#' @details codonBiasTest tests within-family preferences. The auto method uses
#'   exact two-sided binomial tests for two codons, multinomial simulation if any
#'   expected count is below five for larger families, and Pearson chi-square
#'   otherwise. Explicit methods are chisq, G (asymptotic likelihood ratio) and
#'   simulate. Tests assume independent codon choices under the specified model.
#'   Significance alone does not identify an evolutionary cause.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param code Table ID or named map accepted by geneticCode(). Defaults to the analysis code or 1.
#' @param method Use "auto", "chisq", "G", "simulate".
#' @param background Fixed positive weights named for every sense codon, normalized
#'   within each family. Default is uniform.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{globalBiasTest}}, \code{\link{codonEnrichmentTest}},
#'   \code{\link{codonHomogeneityTest}}
#' @family codon count tests
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' codonBiasTest(dna, B = 99)
codonBiasTest <- function(x,code=NULL,method="auto",background=NULL,B=1999L,adjust="BH") {
    method <- match.arg(method,c("auto","chisq","G","simulate"))
    B <- .test_B(B)
    a <- .test_counts(x,code)
    m <- a$m
    w <- .null_weights(m,background)
    rows <- list()
    for(i in seq_len(nrow(m))) for(f in names(a$fam)) {
        j <- a$fam[[f]]
        v <- m[i,j]
        n <- sum(v)
        if(n==0) next
        pr <- w[j]/sum(w[j])
        e <- n*pr
        sparse <- min(e)<5
        choice <- method
        if(choice=="auto") choice <- if(length(j)==2) "binomial" else if(sparse) "simulate" else "chisq"
        stat <- .discrepancy(v,e,choice=="G")
        p <- switch(choice,
            binomial=stats::binom.test(v[1],n,pr[1])$p.value,
            simulate={
                draws <- stats::rmultinom(B,n,pr)
                .mc_tail(colSums((draws-e)^2/e),stat)
            },
            stats::pchisq(stat,length(j)-1,lower.tail=FALSE))
        rows[[length(rows)+1L]] <- data.frame(sample=rownames(m)[i],amino_acid=f,
            n=n,method=choice,statistic=stat,df=length(j)-1,sparse=sparse,
            Cohen_w=sqrt(.discrepancy(v,e,FALSE)/n),p=p)
    }
    if(!length(rows)) stop("No represented synonymous family.")
    .adjust_tests(rows,adjust)
}

#' Estimate and test individual synonymous codon proportions
#'
#' @details codonEnrichmentTest uses marginal exact two-sided binomial tests. Tests
#'   assume independent codon choices under the specified model. Significance alone
#'   does not identify an evolutionary cause.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param code Table ID or named map accepted by geneticCode(). Defaults to the analysis code or 1.
#' @param background Fixed positive weights named for every sense codon, normalized
#'   within each family. Default is uniform.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{codonBiasTest}}, \code{\link{globalBiasTest}},
#'   \code{\link{codonHomogeneityTest}}
#' @family codon count tests
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' codonEnrichmentTest(dna)
codonEnrichmentTest <- function(x,code=NULL,background=NULL,adjust="BH") {
    a <- .test_counts(x,code)
    m <- a$m
    w <- .null_weights(m,background)
    rows <- list()
    for(i in seq_len(nrow(m))) for(f in names(a$fam)) {
        j <- a$fam[[f]]
        n <- sum(m[i,j])
        if(!n) next
        pr <- w[j]/sum(w[j])
        for(k in seq_along(j)) {
            v <- m[i,j[k]]
            b <- stats::binom.test(v,n,pr[k])
            rows[[length(rows)+1L]] <- data.frame(sample=rownames(m)[i],amino_acid=f,
                codon=colnames(m)[j[k]],count=v,n=n,observed=v/n,expected=pr[k],
                ratio=v/n/pr[k],lower=b$conf.int[1],upper=b$conf.int[2],p=b$p.value)
        }
    }
    if(!length(rows)) stop("No represented synonymous family.")
    .adjust_tests(rows,adjust)
}

#' Compare synonymous count tables across samples within each family
#'
#' @details codonHomogeneityTest compares samples within families, removing empty
#'   margins. Auto selects Pearson for adequate expected counts, Fisher for sparse
#'   two-by-two tables and fixed-margin Pearson simulation otherwise. Explicit
#'   methods are chisq, G, fisher and simulate. Exact large tables may be expensive.
#'   The displayed statistic is Pearson except for G, including when the p-value
#'   comes from an exact test. Effects are Cohen's w or Cramer's V. Tests assume
#'   independent codon choices under the specified model. Significance alone does
#'   not identify an evolutionary cause.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param code Table ID or named map accepted by geneticCode(). Defaults to the analysis code or 1.
#' @param method Use "auto", "chisq", "G", "simulate" or "fisher".
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{codonBiasTest}}, \code{\link{globalBiasTest}},
#'   \code{\link{codonEnrichmentTest}}
#' @family codon count tests
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' codonHomogeneityTest(dna, B = 99)
codonHomogeneityTest <- function(x,code=NULL,method="auto",B=1999L,adjust="BH") {
    method <- match.arg(method,c("auto","chisq","G","fisher","simulate"))
    B <- .test_B(B)
    a <- .test_counts(x,code)
    if(nrow(a$m)<2) stop("At least two samples required.")
    rows <- lapply(names(a$fam),function(f) {
        v <- a$m[,a$fam[[f]],drop=FALSE]
        v <- v[rowSums(v)>0,colSums(v)>0,drop=FALSE]
        n <- sum(v)
        p <- stat <- effect <- NA_real_
        sparse <- NA
        choice <- "insufficient"
        if(min(dim(v))>=2) {
            e <- outer(rowSums(v),colSums(v))/n
            sparse <- min(e)<5
            choice <- method
            if(method=="auto") choice <- if(!sparse) "chisq" else if(all(dim(v)==2)) "fisher" else "simulate"
            stat <- .discrepancy(v,e,choice=="G")
            effect <- sqrt(.discrepancy(v,e,FALSE)/(n*(min(dim(v))-1)))
            p <- switch(choice, fisher=stats::fisher.test(v)$p.value,
                simulate=stats::chisq.test(v,simulate.p.value=TRUE,B=B)$p.value,
                stats::pchisq(stat,prod(dim(v)-1),lower.tail=FALSE))
        }
        data.frame(amino_acid=f,n=n,samples=nrow(v),codons=ncol(v),method=choice,
                   statistic=stat,sparse=sparse,Cramer_V=effect,p=p)
    })
    .adjust_tests(rows,adjust)
}

#' Test A versus T and G versus C parity at third positions
#'
#' @details pr2Test tests A/(A+T) and G/(G+C) against one half at third positions.
#'   Tests assume independent codon choices under the specified model. Significance
#'   alone does not identify an evolutionary cause.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param code Table ID or named map accepted by geneticCode(). Defaults to the analysis code or 1.
#' @param fourfold Use only synonymous fourfold blocks sharing the first two bases.
#'   FALSE includes all sense codons.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{plotPR2}}, \code{\link{get_pr2}}, \code{\link{pr2_seqs}}
#' @family codon count tests
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' pr2Test(dna)
pr2Test <- function(x,code=NULL,fourfold=TRUE,adjust="BH") {
    a <- .test_counts(x,code)
    m <- a$m
    if(fourfold) {
        prefix <- substr(colnames(m),1,2)
        blocks <- split(seq_len(ncol(m)),prefix)
        aa <- geneticCode(a$code)[colnames(m)]
        j <- unlist(Filter(function(k) length(k)==4 && length(unique(aa[k]))==1,blocks))
        m <- m[,j,drop=FALSE]
    }
    rows <- list()
    for(i in seq_len(nrow(m))) for(pair in c("AT","GC")) {
        v <- vapply(strsplit(pair,"")[[1]],function(b) sum(m[i,endsWith(colnames(m),b)]),0)
        n <- sum(v)
        ci <- c(NA_real_,NA_real_)
        p <- NA_real_
        if(n>0) {
            b <- stats::binom.test(v[1],n)
            ci <- b$conf.int
            p <- b$p.value
        }
        rows[[length(rows)+1L]] <- data.frame(sample=rownames(m)[i],pair=pair,
            first=v[1],second=v[2],fraction=if(n) v[1]/n else NA_real_,
            lower=ci[1],upper=ci[2],p=p)
    }
    .adjust_tests(rows,adjust)
}

#' Compare observed ENC with simulated synonymous assignments
#'
#' @details encTest uses the lower tail of simulated effective numbers of codons
#'   with amino acid totals fixed. Its limits are central 95 percent null quantiles.
#'   Tests assume independent codon choices under the specified model. Significance
#'   alone does not identify an evolutionary cause.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param code Table ID or named map accepted by geneticCode(). Defaults to the analysis code or 1.
#' @param background Fixed positive weights named for every sense codon, normalized
#'   within each family. Default is uniform.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return Observed ENC, simulated mean, null limits and raw and adjusted p-values by sample.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{expectedENC}}, \code{\link{enc_ratio}}
#' @family codon count tests
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' encTest(dna, B = 99)
encTest <- function(x,code=NULL,background=NULL,B=1999L,adjust="BH") {
    B <- .test_B(B)
    a <- .test_counts(x,code)
    m <- a$m
    w <- .null_weights(m,background)
    fam <- .families(m,a$code)
    rows <- lapply(seq_len(nrow(m)),function(i) {
        # Simulate synonymous assignments conditional on the amino acid totals.
        sim <- matrix(0,B,ncol(m),dimnames=list(NULL,colnames(m)))
        for(j in fam) sim[,j] <- t(stats::rmultinom(B,sum(m[i,j]),w[j]))
        enc <- .enc_matrix(rbind(m[i,,drop=FALSE],sim),a$code)
        obs <- unname(enc[1])
        null <- enc[-1]
        if(!is.finite(obs)) return(data.frame(sample=rownames(m)[i],ENC=NA_real_,
              expected=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_))
        ci <- stats::quantile(null,c(.025,.975),names=FALSE)
        data.frame(sample=rownames(m)[i],ENC=obs,expected=mean(null),
                   lower=ci[1],upper=ci[2],p=.mc_tail(-null,-obs))
    })
    .adjust_tests(rows,adjust)
}

#' Test the sum of family Pearson statistics under conditional multinomial sampling
#'
#' @details globalBiasTest sums family Pearson statistics per sample and simulates
#'   independent multinomials conditional on each amino acid total. Tests assume
#'   independent codon choices under the specified model. Significance alone does
#'   not identify an evolutionary cause.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param code Table ID or named map accepted by geneticCode(). Defaults to the analysis code or 1.
#' @param background Fixed positive weights named for every sense codon, normalized
#'   within each family. Default is uniform.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A table with sample, codon total, discrepancy, simulation count and raw and adjusted p-values.
#' @seealso \code{\link{codonBiasTest}}, \code{\link{codonEnrichmentTest}},
#'   \code{\link{codonHomogeneityTest}}
#' @family codon count tests
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' globalBiasTest(dna, B = 99)
globalBiasTest <- function(x,code=NULL,background=NULL,B=1999L,adjust="BH") {
    a <- .test_counts(x,code)
    w <- .null_weights(a$m,background)
    B <- .test_B(B)
    .adjust_tests(lapply(seq_len(nrow(a$m)),function(i) {
        obs <- n <- 0
        sim <- numeric(B)
        for(j in a$fam) {
            v <- a$m[i,j]
            if(!sum(v)) next
            n <- n+sum(v)
            e <- sum(v)*w[j]/sum(w[j])
            obs <- obs+.discrepancy(v,e,FALSE)
            sim <- sim+colSums((stats::rmultinom(B,sum(v),w[j])-e)^2/e)
        }
        data.frame(sample=rownames(a$m)[i],n=n,statistic=if(n) obs else NA_real_,
                   B=B,p=if(n) .mc_tail(sim,obs) else NA_real_)
    }),adjust)
}
