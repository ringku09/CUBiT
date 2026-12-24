# Sun-style frequency-weighted homozygosity by first-two-base subfamily.
#' Compute frequency-weighted subfamily ENC
#' @noRd
.sun_enc <- function(m,code) {
    aa <- geneticCode(code)[colnames(m)]
    families <- split(seq_len(ncol(m)),paste(aa,substr(colnames(m),1,2)))
    result <- rep(sum(lengths(families)==1),nrow(m))
    names(result) <- rownames(m)
    for(k in unique(lengths(families))) {
        if(k==1) next
        f <- families[lengths(families)==k]
        weight <- score <- numeric(nrow(m))
        for(j in f) {
            v <- m[,j,drop=FALSE]
            n <- rowSums(v)
            weight <- weight+n
            score <- score+n*rowSums(((v+1)/(n+k))^2)
        }
        result <- result+length(f)*ifelse(weight==0,k,weight/score)
    }
    result
}

#' Estimate expected ENC under a curve or conditional simulation
#'
#' @details Auto uses the Wright curve 2 + s + 29 / (s^2 + (1 - s)^2) with s equal
#'   to GC3s for codes 1 and 11. Code 2 or custom weights use simulation conditional
#'   on amino acid totals. Synonyms are equally likely by default. The ratio is
#'   (expected - observed) / expected. This contrast alone cannot identify natural
#'   selection.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid). NULL uses the analysis code when
#'   available, otherwise 1.
#' @param method Use "auto", "wright" or "simulate".
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param background Fixed positive weights named for every sense codon, normalized
#'   within each family. Default is uniform.
#' @return A data frame of identifiers, method, GC3s, observed ENC, expectation and
#'   ratio.
#' @references Wright F (1990). The effective number of codons used in a gene. Gene
#'   87, 23-29.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{enc_ratio}}, \code{\link{encratio_tab}}
#' @family codon comparisons
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' expectedENC(dna)
expectedENC <- function(x,code=NULL,method="auto",B=1999L,background=NULL) {
    a <- .test_counts(x,code)
    method <- match.arg(method,c("auto","wright","simulate"))
    if(method=="auto") method <- if(a$code==2 || !is.null(background)) "simulate" else "wright"
    if(method=="wright" && (a$code==2 || !is.null(background)))
        stop("The standard-code curve cannot use code 2 or custom weights.")
    m <- a$m
    j <- unlist(a$fam,use.names=FALSE)
    g <- .ratio(rowSums(m[,j[grepl("[CG]$",colnames(m)[j])],drop=FALSE]),rowSums(m[,j,drop=FALSE]))
    ex <- if(method=="simulate") encTest(m,a$code,background,B)$expected else 2+g+29/(g^2+(1-g)^2)
    obs <- .enc_matrix(m,a$code)
    data.frame(id=rownames(m),method=method,GC3s=g,ENC=obs,expected=ex,
               ratio=.ratio(ex-obs,ex),row.names=NULL)
}

#' Calculate CAI against a pooled or explicit CDS reference
#'
#' @details The codon adaptation index is the geometric mean of relative synonymous
#'   weights. Each weight divides a reference count by the maximum for its family.
#'   Singletons are excluded. Without smoothing, absent families give NA and unseen
#'   codons in represented families give zero. A pooled reference describes
#'   similarity to that pool.
#' @param x Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @param reference Use "pooled" or an external vector of coding sequences.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid).
#' @param pseudocount Nonnegative amount added to every pooled reference count.
#' @return Named vector of CAI values.
#' @references Sharp PM and Li WH (1987). The codon adaptation index. Nucleic Acids
#'   Research 15, 1281-1295.
#' @seealso \code{\link{get_cai.enc}}, \code{\link{cai_seqs}}, \code{\link{plotCAI}}
#' @family codon comparisons
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' calculateCAI(dna)
calculateCAI <- function(x,reference="pooled",code=1L,pseudocount=0) {
    m <- codonCounts(x,code)
    ref <- if(identical(reference,"pooled")) m else codonCounts(reference,code)
    .cai(m,ref,code,pseudocount)
}
#' Combine reference weights into per-sequence geometric means
#' @noRd
.cai <- function(m,ref,code,pseudocount) {
    if(!is.numeric(pseudocount)||length(pseudocount)!=1||!is.finite(pseudocount)||pseudocount<0)
        stop("Use a nonnegative pseudocount.")
    n <- colSums(ref)+pseudocount
    w <- rep(NA_real_,length(n))
    for(j in .families(m,code)) if(length(j)>1 && max(n[j])>0) w[j] <- n[j]/max(n[j])
    multi <- unlist(Filter(function(j)length(j)>1,.families(m,code)),use.names=FALSE)
    apply(m,1,function(v){
        j <- multi[v[multi]>0]
        if(!length(j)||anyNA(w[j])) return(NA_real_)
        exp(sum(v[j]*log(w[j]))/sum(v[j]))
    })
}

#' Tabulate codon classes used in P2
#'
#' @details P2 = (WWC + SST) / (WWY + SSY), where W means A or T, S means G or C and
#'   Y means C or T. A zero denominator gives NA.
#' @param sequence Character vector of in-frame coding sequences in coding
#'   orientation. Unique names identify samples.
#' @return A table with WWC, WWT, SSC, SST, WWY, SSY and P2 by sequence.
#' @seealso \code{\link{get_p2}}, \code{\link{rscu2p2}}, \code{\link{plotP2}}
#' @family codon comparisons
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' p2Components(dna)
p2Components <- function(sequence) {
    s <- .dna(sequence)
    a <- t(vapply(s,function(v){
        if(grepl("[^ACGT]",v)) stop("Use unambiguous DNA.")
        cod <- extract_codons(v)
        vapply(c(WWC="^[AT]{2}C",WWT="^[AT]{2}T",SSC="^[GC]{2}C",SST="^[GC]{2}T"),
               function(p)sum(grepl(p,cod)),0)
    },numeric(4)))
    data.frame(id=names(s),a,WWY=a[,1]+a[,2],SSY=a[,3]+a[,4],
               P2=.ratio(a[,1]+a[,4],rowSums(a)),row.names=NULL)
}

#' Count samples exceeding an RSCU threshold by codon
#'
#' @details A codon is universal only if its RSCU strictly exceeds the threshold in
#'   every sample of the group.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param group Optional group labels in sample order.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid). NULL uses the analysis code when
#'   available, otherwise 1.
#' @param threshold Strict lower cutoff for high RSCU.
#' @return A table per group and codon with observed and total samples, mean RSCU,
#'   exceedances and universality.
#' @seealso \code{\link{get_rscu}}, \code{\link{rusc_seq}},
#'   \code{\link{codonCounts}}, \code{\link{codonEntropy}}
#' @family codon comparisons
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' codonPreference(dna)
codonPreference <- function(x,group=NULL,code=NULL,threshold=1.6) {
    a <- .test_counts(x,code)
    if(length(threshold)!=1 || !is.numeric(threshold) || !is.finite(threshold) || threshold<0)
        stop("Invalid threshold.")
    g <- .plot_group(group,nrow(a$m))
    do.call(rbind,lapply(levels(g),function(k){
        m <- a$m[g==k,,drop=FALSE]
        for(j in a$fam) {
            v <- m[,j,drop=FALSE]
            m[,j] <- length(j)*.ratio(v,rowSums(v))
        }
        m <- m[,unlist(a$fam,use.names=FALSE),drop=FALSE]
        high <- colSums(m>threshold,na.rm=TRUE)
        n <- colSums(is.finite(m))
        data.frame(group=k,codon=colnames(m),AA=unname(geneticCode(a$code)[colnames(m)]),
            observed=n,total=nrow(m),mean_RSCU=ifelse(n>0,colMeans(m,na.rm=TRUE),NA_real_),
            high=high,universal=high==nrow(m),row.names=NULL)
    }))
}

#' Select requested metrics from a result or summary table
#' @noRd
.summary_matrix <- function(x,metrics) {
    if(!is.null(x$concatenated)) x <- x$concatenated
    if(!is.null(x$summary)) x <- x$summary
    if(!is.data.frame(x) || !length(metrics) || !all(metrics %in% names(x)))
        stop("Supply an analysis with the requested metrics.")
    x[,metrics,drop=FALSE]
}
#' Compare selected summary metrics between groups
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
#' @param x A cubit result or a data frame with the indicated summary columns.
#' @param group Group labels in sample order. Factor levels determine contrast
#'   order. At least two replicates per group.
#' @param metrics Summary columns for comparison.
#' @param method Choose "auto" for rank tests or specify a test from the details.
#' @param block Optional matched set identifier per row. Each set contains each
#'   group once. For RDA only, arbitrary exchangeability strata are permitted.
#' @param B Positive integer number of simulations or permutations. Set the random
#'   seed before calling for reproducibility.
#' @param adjust Method for stats::p.adjust across nonmissing tests within this
#'   call, usually BH, Holm (holm) or none.
#' @return A data frame with test statistics and raw p-values. Families of tests
#'   also report adjusted p-values where applicable.
#' @seealso \code{\link{cubGroupTest}}, \code{\link{cubPostHoc}},
#'   \code{\link{differentialCodonTest}}, \code{\link{cubDiagnostics}}
#' @family codon comparisons
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' g <- rep(c("low", "high"), each = 4)
#' compareCUB(cubit(dna), g)
compareCUB <- function(x,group,metrics=c("GC3","GC3s","ENC","P2"),method="auto",
                       block=NULL,B=1999L,adjust="BH") {
    cubGroupTest(.summary_matrix(x,metrics),group,method,block,B,adjust)
}

#' Summarize codon metrics by annotated strand
#'
#' @details Differences can reflect which genes occur on each strand. Repeated genes
#'   from a genome are not independent replicates.
#' @param x A gene panel with gene_summary or a result or table with the requested
#'   metrics.
#' @param strand A plus or minus sign per row, inferred from gene metadata if
#'   available.
#' @param metrics Summary columns for comparison.
#' @return One row per strand and metric with finite count, mean and standard
#'   deviation.
#' @seealso \code{\link{composition}}, \code{\link{get_component}},
#'   \code{\link{nucl_freq}}, \code{\link{plotComposition}}
#' @family codon comparisons
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' strandAnalysis(cubit(dna), rep(c("+", "-"), 4))
strandAnalysis <- function(x,strand=NULL,metrics=c("GC3","GC3s","ENC","P2")) {
    if(!is.null(x$gene_summary)) {
        if(is.null(strand)) strand <- x$gene_summary$strand
        x <- x$gene_summary
    }
    m <- .summary_matrix(x,metrics)
    if(length(strand)!=nrow(m)||!all(strand %in% c("+","-")))
        stop("Supply a verified + or - strand per row.")
    do.call(rbind,lapply(unique(strand),function(k) {
        a <- m[strand==k,,drop=FALSE]
        data.frame(strand=k,metric=metrics,n=colSums(is.finite(as.matrix(a))),
            mean=vapply(a,function(z)if(any(is.finite(z))) mean(z,na.rm=TRUE) else NA_real_,0),
            sd=vapply(a,stats::sd,0,na.rm=TRUE),row.names=NULL)
    }))
}

#' Compare Wright-style and Sun-style ENC estimates
#'
#' @details The Wright-style estimate averages unbiased homozygosity within each
#'   degeneracy class, bounded below by the reciprocal of class size. Missing
#'   classes give NA. The Sun-style option splits families by the first two bases,
#'   adds unit pseudocounts, weights by observed frequency and assigns full
#'   diversity to absent classes.
#' @param x Coding sequences, a cubit result with counts or a raw count matrix with
#'   one column per sense codon.
#' @param code NCBI translation table 1 (standard), 2 (vertebrate mitochondrial) or
#'   11 (bacterial, archaeal and plastid). NULL uses the analysis code when
#'   available, otherwise 1.
#' @return A table with both ENC estimates and the Sun-style estimate minus the
#'   Wright-style estimate.
#' @references Wright F (1990). The effective number of codons used in a gene. Gene
#'   87, 23-29. Sun X, Yang Q and Xia X (2013). An improved implementation of
#'   effective number of codons (Nc). Molecular Biology and Evolution 30, 191-196.
#' @seealso \code{\link{get_ENC}}, \code{\link{ComputeNEC}},
#'   \code{\link{expectedENC}}, \code{\link{enc_ratio}}
#' @family codon comparisons
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' sensitivityAnalysis(dna)
sensitivityAnalysis <- function(x,code=NULL) {
    a <- .test_counts(x,code)
    base <- .enc_matrix(a$m,a$code)
    sun <- .sun_enc(a$m,a$code)
    data.frame(id=rownames(a$m),wright=base,sun=sun,difference=sun-base,row.names=NULL)
}
