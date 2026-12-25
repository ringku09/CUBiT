# Each element is a coding unit. Never introduce adjacency at a gene boundary.
.context_cds <- function(x,code) {
    x <- .dna(x)
    q <- validateCDS(x,code)
    if(any(q$status!="ok")) stop("Invalid CDS: ",paste(q$id[q$status!="ok"],collapse=", "))
    aa <- geneticCode(code)
    lapply(x,function(s) {
        z <- extract_codons(s)
        z[aa[z]!="*"]
    })
}

#' Count ordered codon pairs within coding sequences
#'
#' @param x Character vector of in-frame coding sequences, one per gene.
#' @param code Translation table ID or named genetic code.
#' @param lag Positive integer distance in codons. One gives adjacent pairs.
#' @details Both codons must belong to the same CDS. A terminal stop never
#'   contributes. The matrix sums to the number of eligible within-CDS pairs.
#' @return Integer matrix, upstream codons in rows and downstream codons in columns.
#' @seealso \code{\link{codonPairBias}}, \code{\link{dinucleotideByFrame}}
#' @export
#' @examples
#' codonPairCounts(c("GCTGCCGCT","GCTTAA"))["GCT","GCC"]
codonPairCounts <- function(x,code=1L,lag=1L) {
    if(!is.numeric(lag)||length(lag)!=1L||!is.finite(lag)||lag<1||lag!=floor(lag))
        stop("Use a positive integer lag.")
    aa <- geneticCode(code)
    keys <- names(aa)[aa!="*"]
    k <- length(keys)
    bins <- lapply(.context_cds(x,code),function(z) {
        if(length(z)<=lag) return(integer())
        i <- seq_len(length(z)-lag)
        j <- match(z,keys)
        j[i]+k*(j[i+lag]-1L)
    })
    matrix(tabulate(unlist(bins,use.names=FALSE),nbins=k*k),k,k,dimnames=list(keys,keys))
}

#' Describe ordered pair enrichment against independent endpoint frequencies
#'
#' @inheritParams codonPairCounts
#' @param pseudocount Positive smoothing constant in the log ratio.
#' @details Expected counts equal row total times column total divided by
#'   all pairs. Enrichment is log2((observed+pseudocount)/(expected+pseudocount)).
#'   Cells with zero exposure have NA enrichment. This marginal model does
#'   not control for amino acid pairs, overlapping observations or gene composition.
#' @return Long table with upstream, downstream, observed, expected and log2_ratio.
#' @seealso \code{\link{plotCodonPairs}}
#' @export
#' @examples
#' head(codonPairBias("GCTGCCGCT"))
codonPairBias <- function(x,code=1L,lag=1L,pseudocount=0.5) {
    if(!is.numeric(pseudocount)||length(pseudocount)!=1L||
       !is.finite(pseudocount)||pseudocount<=0) stop("Use positive smoothing.")
    m <- codonPairCounts(x,code,lag)
    e <- outer(rowSums(m),colSums(m))
    if(sum(m)>0) e <- e/sum(m) else e[] <- NA_real_
    r <- log2((m+pseudocount)/(e+pseudocount))
    r[!is.finite(e)|e==0] <- NA_real_
    d <- expand.grid(upstream=rownames(m),downstream=colnames(m),
                     stringsAsFactors=FALSE,KEEP.OUT.ATTRS=FALSE)
    data.frame(d,observed=c(m),expected=c(e),log2_ratio=c(r))
}

#' Plot a heatmap of ordered codon-pair enrichment
#'
#' @inheritParams codonPairBias
#' @param codons Optional unique sense codons to show on both axes. By
#'   default use all codons involved in observed pairs.
#' @return Invisibly the matrix of log2 ratios. Grey indicates zero exposure.
#' @details Positive ratios are red, negative ratios blue. The color scale
#'   is symmetric about zero. The full dataset determines expectations.
#' @export
#' @examples
#' plotCodonPairs(c("GCTGCCGCT","GCTGCTGCC"))
plotCodonPairs <- function(x,code=1L,lag=1L,pseudocount=0.5,codons=NULL) {
    d <- codonPairBias(x,code,lag,pseudocount)
    ids <- unique(d$upstream)
    if(!sum(d$observed)) stop("No within-CDS pairs at this lag.")
    if(is.null(codons)) {
        a <- d[d$observed>0,]
        codons <- ids[ids %in% union(a$upstream,a$downstream)]
    }
    if(!is.character(codons)||!length(codons)||anyDuplicated(codons)||
       !all(codons %in% ids)) stop("Select unique sense codons.")
    m <- matrix(d$log2_ratio,length(ids),dimnames=list(ids,ids))[codons,codons,drop=FALSE]
    n <- nrow(m)
    lim <- max(abs(m),0.01,na.rm=TRUE)
    old <- graphics::par(mar=c(5,5,3,1))
    on.exit(graphics::par(old))
    edges <- seq(.5,n+.5)
    graphics::plot.new()
    graphics::plot.window(range(edges),range(edges),xaxs="i",yaxs="i")
    graphics::rect(.5,.5,n+.5,n+.5,col="grey85",border=NA)
    graphics::image(edges,edges,t(m[n:1,,drop=FALSE]),add=TRUE,zlim=c(-lim,lim),
        col=grDevices::colorRampPalette(c("#2166AC","white","#B2182B"))(101))
    for(side in 1:2) graphics::axis(side,seq_len(n),if(side==1) codons else rev(codons),
                          las=2,cex.axis=min(1,26/n))
    graphics::title("Codon pair enrichment",sub=sprintf("log2 ratio: blue -%.2f to red +%.2f",lim,lim),
                    xlab="Downstream",ylab="Upstream")
    invisible(m)
}

#' Count dinucleotides by position in the coding frame
#'
#' @inheritParams codonPairCounts
#' @return Data frame with 16 pairs per frame, counts and within-frame fractions.
#'   Frame 31 spans consecutive sense codons in the same gene. An empty
#'   frame has zero counts and undefined fractions.
#' @export
#' @examples
#' subset(dinucleotideByFrame("GCTGCC"), count > 0)
dinucleotideByFrame <- function(x,code=1L) {
    z <- .context_cds(x,code)
    b <- c("A","C","G","T")
    ids <- c(outer(b,b,paste0))
    all <- unlist(z,use.names=FALSE)
    across <- unlist(lapply(z,function(v) {
        if(length(v)<2L) return(character())
        paste0(substr(v[-length(v)],3,3),substr(v[-1L],1,1))
    }),use.names=FALSE)
    frames <- list("12"=substr(all,1,2),"23"=substr(all,2,3),"31"=across)
    do.call(rbind,lapply(names(frames),function(f) {
        n <- tabulate(match(frames[[f]],ids),16)
        data.frame(frame=f,pair=ids,count=n,fraction=if(sum(n)) n/sum(n) else NA_real_)
    }))
}
