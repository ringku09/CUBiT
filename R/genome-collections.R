.cds_sets <- function(x,file,accession,code) {
    if(sum(!vapply(list(x,file,accession),is.null,TRUE))!=1)
        stop("Supply a CDS collection, coding FASTA paths or accessions.")
    geneticCode(code)
    if(!is.null(accession)) {
        if(anyDuplicated(accession)) stop("Duplicate accession.")
        x <- get_seq(accession)
    }
    if(!is.null(file)) {
        if(!is.character(file)||!length(file)||anyNA(file)) stop("Supply coding FASTA paths.")
        x <- lapply(file,readFASTA)
        if(is.null(names(x))) names(x) <- basename(file)
    }
    if(inherits(x,"cubit_records")) {
        .check_table(x,code)
        x <- x$cds
    }
    if(is.character(x)) x <- list(sample=x)
    if(!is.list(x)||is.data.frame(x)||!length(x)||is.null(names(x))||
       anyNA(names(x))||any(!nzchar(trimws(names(x))))||anyDuplicated(names(x)))
        stop("Use unique nonempty sample names.")
    lapply(x,function(s) {
        if(!is.character(s)||!length(s)||is.null(names(s))||anyNA(names(s))||
           any(!nzchar(trimws(names(s))))||anyNA(s)) stop("Name every CDS in each sample.")
        tables <- unique(stats::na.omit(.tag(names(s),"transl_table")))
        if(any(vapply(tables,.different_code,logical(1),y=code)))
            stop("Translation table mismatch. Split input by code.")
        s
    })
}

#' Analyze all annotated coding sequences in one or more samples
#'
#' @param x Named list of named CDS vectors, a named CDS vector or readGenBank output.
#' @param file One coding FASTA path per sample, optionally named by sample.
#' @param accession NCBI nucleotide accession IDs with annotated CDSs.
#' @param code Required translation table ID or static genetic code shared by the set.
#' @details Choose one input. Supply coding-oriented, spliced sequences. This
#'   function does not predict genes or select transcripts. Duplicate headers
#'   within vectors are indexed separately. Each record contributes separately.
#'   Partial features and frame offsets are excluded by validateGene. Only
#'   recognized terminal exceptions are handled. Inspect other annotations first.
#'   GC3 weights genes by their retained sense length. Invalid-only samples
#'   have missing pooled statistics and counts, with reasons in quality.
#' @return List with summary by sample, pooled counts, per-record quality,
#'   individual cubit analyses (NULL for no passing CDSs) and code.
#' @seealso \code{\link{sharedGenePanel}}
#' @export
#' @examples
#' s <- list(A=c(x="GCTGCC",y="TTTTAA"), B=c(x="GCT",y="NNN"))
#' genomeCUB(s,code=11)$summary
genomeCUB <- function(x=NULL,file=NULL,accession=NULL,code) {
    sets <- .cds_sets(x,file,accession,code)
    aa <- geneticCode(code)
    sense <- names(aa)[aa!="*"]
    counts <- matrix(NA_real_,length(sets),length(sense),dimnames=list(names(sets),sense))
    fits <- logs <- rows <- stats::setNames(vector("list",length(sets)),names(sets))
    for(i in seq_along(sets)) {
        s <- sets[[i]]
        id <- names(sets)[i]
        v <- lapply(seq_along(s),function(j) validateGene(s[[j]],names(s)[j],code))
        status <- vapply(v,"[[","","status")
        ok <- status=="ok"
        key <- make.unique(names(s))
        logs[[i]] <- data.frame(sample=id,id=key,header=names(s),status=status,
                                removed_stop=vapply(v,"[[","","removed_stop"),row.names=NULL)
        total <- gc <- NA_real_
        if(any(ok)) {
            dna <- stats::setNames(vapply(v[ok],"[[","","sequence"),key[ok])
            fit <- cubit(dna,code=code)
            fits[[i]] <- fit
            counts[i,] <- colSums(fit$counts)[sense]
            total <- sum(counts[i,])
            gc <- sum(counts[i,substr(sense,3,3) %in% c("G","C")])/total
        }
        rows[[i]] <- data.frame(sample=id,input=length(s),passed=sum(ok),
                                excluded=sum(!ok),codons=total,GC3=gc)
    }
    list(summary=do.call(rbind,unname(rows)),counts=counts,
         quality=do.call(rbind,unname(logs)),analyses=fits,code=code)
}

#' Compare shared gene symbols across samples using a curated alias map
#'
#' @inheritParams genomeCUB
#' @param aliases Optional named character vector mapping alias names to
#'   canonical symbols in one step. Matching ignores case and preserves punctuation.
#' @param genes Optional explicit panel, in order. Otherwise use the intersection
#'   of nonempty mapped gene symbols, ordered as in the first sample.
#' @details Uses gene tags or bare names. It does not infer orthology, reconcile
#'   isoforms or search genomic DNA. Duplicate symbols remain ambiguous. Apply
#'   a common curated mapping only where biologically justified. For the
#'   specialized mitochondrial dictionary use cubit directly.
#' @return List with the requested panel, a complete mapping log and a cubit
#'   panel analysis. Inspect analysis$quality for failed and duplicate genes.
#' @seealso \code{\link{genomeCUB}}
#' @export
#' @examples
#' s <- list(A=c(x1="GCTGCC",y="TTT"),B=c(X="GCT",Y="TTC"))
#' sharedGenePanel(s,code=1,aliases=c(x1="X"))$genes
sharedGenePanel <- function(x=NULL,file=NULL,accession=NULL,code,aliases=NULL,genes=NULL) {
    sets <- .cds_sets(x,file,accession,code)
    norm <- function(z) toupper(trimws(z))
    if(!is.null(aliases)) {
        if(!is.character(aliases)||is.null(names(aliases))||anyNA(aliases)||
           anyNA(names(aliases))||any(!nzchar(norm(aliases)))||
           any(!nzchar(norm(names(aliases))))||anyDuplicated(norm(names(aliases)))||
           any(norm(aliases) %in% norm(names(aliases))))
            stop("Supply a unique one-step alias map with nonempty symbols.")
    }
    map <- function(v) {
        v <- norm(v)
        if(length(aliases)) {
            j <- match(v,norm(names(aliases)))
            v[!is.na(j)] <- norm(aliases[j[!is.na(j)]])
        }
        v
    }
    logs <- vector("list",length(sets))
    for(i in seq_along(sets)) {
        h <- names(sets[[i]])
        sym <- .tag(h,"gene")
        bare <- !grepl("[",h,fixed=TRUE)
        sym[bare] <- h[bare]
        sym[is.na(sym)] <- ""
        key <- map(sym)
        logs[[i]] <- data.frame(sample=names(sets)[i],header=h,symbol=sym,gene=key,
             duplicate=nzchar(key)&(duplicated(key)|duplicated(key,fromLast=TRUE)))
        names(sets[[i]]) <- ifelse(bare,key,sub("[[]gene=[^]]+[]]","",h))
        tagged <- !bare & nzchar(key)
        names(sets[[i]])[tagged] <- paste0(names(sets[[i]])[tagged]," [gene=",key[tagged],"]")
    }
    if(is.null(genes)) {
        genes <- unique(Reduce(intersect,lapply(logs,"[[","gene")))
        genes <- genes[nzchar(genes)]
    } else {
        if(!is.character(genes)||anyNA(genes)) stop("Supply gene names.")
        genes <- unname(map(genes))
    }
    if(!length(genes)||any(!nzchar(genes))||anyDuplicated(genes))
        stop("A nonempty panel of unique gene symbols is required.")
    fit <- cubit(sets,genes=genes,code=code,genome_type="other",gene_matching="exact")
    list(genes=genes,mapping=do.call(rbind,logs),analysis=fit)
}
