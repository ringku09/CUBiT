# Paired audits use a static codon map and never change supplied sequences.
.audit_cds <- function(s, aa) {
    s <- chartr("U","T",toupper(gsub("[[:space:]]","",s)))
    if (!nzchar(s) || grepl("[^ACGT]",s)) return(list(error="invalid bases"))
    if (nchar(s) %% 3L) return(list(error="incomplete triplet"))
    at <- seq.int(1L,nchar(s),3L)
    cod <- substring(s,at,at+2L)
    stop_end <- aa[cod[length(cod)]] == "*"
    stop_codon <- if (stop_end) cod[length(cod)] else ""
    if (stop_end) cod <- cod[-length(cod)]
    if (!length(cod)) return(list(error="no sense codons"))
    if (any(aa[cod]=="*")) return(list(error="internal stop"))
    list(error="", cod=cod, protein=unname(aa[cod]), stop=stop_codon,
         gc3=mean(substring(cod,3L) %in% c("G","C")))
}

.audit_pairs <- function(original, alternative, code) {
    if (!is.character(original) || !is.character(alternative) ||
        !is.null(dim(original)) || !is.null(dim(alternative)) ||
        !length(original) || anyNA(original) || anyNA(alternative) ||
        length(original)!=length(alternative)) stop("Supply equal-length nonmissing CDS vectors.")
    ids <- names(original)
    if (is.null(ids) && is.null(names(alternative)) && length(original)==1L) ids <- "pair1"
    else {
        if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) ||
            anyDuplicated(ids) || !setequal(ids,names(alternative)))
            stop("Use matching unique, nonempty identifiers on both vectors.")
        alternative <- alternative[ids]
    }
    aa <- geneticCode(code)
    do.call(rbind,lapply(seq_along(ids),function(i) {
        a <- .audit_cds(original[[i]],aa)
        b <- .audit_cds(alternative[[i]],aa)
        valid <- a$error=="" && b$error==""
        equal_length <- valid && length(a$cod)==length(b$cod)
        same <- valid && identical(a$protein,b$protein)
        status <- if (!valid) "invalid CDS" else if (!equal_length) "length mismatch" else
            if (!same) "protein mismatch" else if (nzchar(a$stop)!=nzchar(b$stop))
                "stop presence mismatch" else "pass"
        data.frame(id=ids[i],status=status,original_error=a$error,alternative_error=b$error,
            same_protein=if (valid) same else NA,
            same_stop=if (valid) identical(a$stop,b$stop) else NA,
            codons=if (same) length(a$cod) else NA_integer_,
            changed=if (same) sum(a$cod!=b$cod) else NA_integer_,
            GC3_original=if (same) a$gc3 else NA_real_,
            GC3_alternative=if (same) b$gc3 else NA_real_)
    }))
}

#' Check translation agreement in paired coding sequences
#'
#' @param original,alternative Equal-length character vectors of coding DNA or RNA.
#'   Use the same unique identifiers on both vectors. A single pair can be unnamed.
#' @param code One translation table ID or a named 64-codon map for both inputs.
#' @details Uses static codon assignments throughout, including the first triplet.
#'   Initiation overrides, introns and exceptional recoding are not modeled.
#'   A pass requires identical peptides and matching presence of a terminal stop.
#'   Different stop identities are reported separately. Ambiguity, partial triplets
#'   and internal stops are errors even when present in both sequences.
#' @return A data frame in original order with ID, status, per-input errors,
#'   peptide agreement and terminal stop identity. Invalid comparisons return NA
#'   for the agreement indicators.
#' @seealso \code{\link{compareCodons}}
#' @export
#' @examples
#' validateTranslation("GCTTAA", "GCCTAG")
validateTranslation <- function(original,alternative,code=1L) {
    .audit_pairs(original,alternative,code)[,1:6]
}

#' Compare synonymous changes in supplied coding sequence pairs
#'
#' @inheritParams validateTranslation
#' @details Input pairs are matched by name. The changed count excludes terminal
#'   stops. Composition is reported for identical peptides, including those
#'   with a terminal stop presence warning. Filter on status for strict comparisons.
#' @return The validation table plus sense length in codons, changed codons,
#'   both GC3 fractions and their difference (alternative minus original).
#' @seealso \code{\link{validateTranslation}}, \code{\link{benchmarkOptimization}}
#' @export
#' @examples
#' compareCodons("GCTAAA", "GCCAAA")
compareCodons <- function(original,alternative,code=1L) {
    d <- .audit_pairs(original,alternative,code)
    d$delta_GC3 <- d$GC3_alternative-d$GC3_original
    d
}

#' Audit supplied outputs from multiple codon optimization methods
#'
#' @param original Named character vector of reference CDSs with unique IDs.
#' @param outputs Named list of named character vectors, one per method, all
#'   covering the same IDs as original. Method labels identify data provenance.
#' @param code One translation table ID or a named 64-codon map.
#' @details Each supplied method is evaluated against the same originals.
#'   Summaries of synonymous changes use only IDs passing all methods.
#'   No designs are generated. Neither agreement nor composition predicts yield.
#' @return A list with per-method summary, per-pair details, common passing IDs
#'   and code. Mean changed fractions and GC3 changes give equal weight to IDs
#'   and are NA when no ID passes all methods.
#' @seealso \code{\link{compareCodons}}, \code{\link{plotOptimization}}
#' @export
#' @examples
#' x <- c(a="GCTAAA",b="GGT")
#' d <- benchmarkOptimization(x,list(A=x,B=c(b="GGA",a="GCCAAA")))
#' d$summary
benchmarkOptimization <- function(original,outputs,code=1L) {
    labels <- names(outputs)
    if (is.null(names(original)) || !is.list(outputs) || !length(outputs) ||
        is.null(labels) || anyNA(labels) || any(!nzchar(trimws(labels))) ||
        anyDuplicated(labels)) stop("Name the original sequences and every method uniquely.")
    ds <- lapply(outputs,function(y) compareCodons(original,y,code))
    common <- Reduce(intersect,lapply(ds,function(d) d$id[d$status=="pass"]))
    rows <- lapply(seq_along(ds),function(i) {
        d <- ds[[i]]
        j <- d$id %in% common
        data.frame(method=labels[i],pairs=nrow(d),passed=sum(d$status=="pass"),
            invalid=sum(d$status=="invalid CDS"),common=sum(j),
            mean_changed_fraction=if (any(j)) mean(d$changed[j]/d$codons[j]) else NA_real_,
            mean_delta_GC3=if (any(j)) mean(d$delta_GC3[j]) else NA_real_)
    })
    details <- do.call(rbind,lapply(seq_along(ds),function(i)
        data.frame(method=labels[i],ds[[i]])))
    list(summary=do.call(rbind,rows),details=details,common=common,code=code)
}

#' Plot translation audit outcomes for supplied alternatives
#'
#' @param x An object returned by benchmarkOptimization().
#' @return Invisibly returns the status-by-method count matrix used for the plot.
#' @seealso \code{\link{benchmarkOptimization}}
#' @export
#' @examples
#' x <- c(a="GCTAAA",b="GGT")
#' plotOptimization(benchmarkOptimization(x,list(A=x,B=c(b="GGA",a="GCCAAA"))))
plotOptimization <- function(x) {
    if (!is.list(x) || !is.data.frame(x$details) ||
        !all(c("method","status") %in% names(x$details)))
        stop("Supply benchmarkOptimization output.")
    d <- x$details
    levels <- c("pass","invalid CDS","length mismatch","protein mismatch","stop presence mismatch")
    counts <- table(factor(d$status,levels),factor(d$method,unique(d$method)))
    cols <- c("#15796D","#AB382C","#EAB54E","#425499","#9763A9")
    keep <- rowSums(counts)>0
    old <- graphics::par(mar=c(4.5,7,3,1))
    on.exit(graphics::par(old))
    graphics::barplot(counts,horiz=TRUE,las=1,col=cols,border=NA,
                      xlab="Number of sequence pairs",cex.names=0.8)
    graphics::legend("top",inset=c(0,-0.16),xpd=NA,legend=levels[keep],
                     fill=cols[keep],ncol=min(3,sum(keep)),bty="n",cex=.72)
    invisible(counts)
}
