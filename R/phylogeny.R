# Use synthetic FASTA labels to avoid aligner truncation of sample names.
#' Align study sequences for distance estimation
#' @noRd
.align_study <- function(x, method) {
    d <- tempfile()
    dir.create(d)
    on.exit(unlink(d,recursive=TRUE))
    ids <- paste0("seq",seq_along(x))
    input <- file.path(d,"in.fa")
    output <- file.path(d,"out.fa")
    writeLines(as.vector(rbind(paste0(">",ids),unname(x))),input)
    if(method=="ClustalW") {
        exe <- Sys.which(c("clustalw","clustalw2"))
        exe <- unname(exe[nzchar(exe)][1])
        if(is.na(exe)) stop("Install ClustalW on PATH or supply aligned sequences with align_method='none'.")
        args <- c(shQuote(paste0("-INFILE=",input)),shQuote(paste0("-OUTFILE=",output)),
                  "-TYPE=DNA","-OUTPUT=FASTA","-ALIGN","-QUIET")
    } else {
        exe <- Sys.which(if(method=="Muscle") "muscle" else "clustalo")
        if(!nzchar(exe)) stop("Required alignment executable missing from PATH.")
        args <- if(method=="Muscle") c("-align",shQuote(input),"-output",shQuote(output)) else
            c("-i",shQuote(input),"-o",shQuote(output),"--seqtype=DNA","--outfmt=fa")
    }
    status <- system2(exe,args,stdout=TRUE,stderr=TRUE)
    if(!is.null(attr(status,"status")) || !file.exists(output)) stop("Alignment failed: ",paste(status,collapse=" "))
    y <- readFASTA(output)
    if(!setequal(ids,names(y))) stop("Alignment changed sample identifiers.")
    stats::setNames(y[ids],names(x))
}

#' Align or use aligned sequences and infer a neighbour-joining tree
#'
#' @details Use none only for prealigned sequences. The default alignment requires
#'   an external executable.
#' @param phylo_seqs Named DNA character vector with three or more samples.
#' @param align_method ClustalW, ClustalOmega or Muscle (v5) on PATH, or none for an
#'   existing alignment.
#' @param dist_model DNA distance model passed to ape.
#' @param circular Draw a fan tree if TRUE.
#' @param plot Whether to draw the tree.
#' @return An ape phylo tree, invisibly.
#' @seealso \code{\link{plotPhylogeny}}, \code{\link{plotTreeAlignment}}
#' @family tree inference
#' @export
#' @examples
#' if (requireNamespace("ape", quietly = TRUE)) {
#'   s <- c(a = "ACGTACGTACGT", b = "ACGTACGTACGA",
#'          c = "ACGTACGCACGA", d = "ACGTACGCACGT")
#'   get_tree(s, "none", plot = FALSE)
#' }
get_tree <- function(phylo_seqs, align_method="ClustalW", dist_model="K80",
                     circular=TRUE, plot=TRUE) {
    if(!requireNamespace("ape",quietly=TRUE)) stop("Install the ape package for phylogeny.")
    x <- .dna(phylo_seqs)
    method <- match.arg(align_method,c("ClustalW","ClustalOmega","Muscle","none"))
    if(length(x)<3 || any(grepl("[^ACGTRYSWKMBDHVN-]",x)) || any(!nzchar(x)))
        stop("Supply at least three nonempty DNA sequences.")
    if(method!="none") x <- .align_study(x,method)
    if(length(unique(nchar(x)))!=1L) stop("Aligned sequences must have equal lengths.")
    mat <- do.call(rbind,strsplit(x,"",fixed=TRUE))
    rownames(mat) <- names(x)
    d <- ape::dist.dna(ape::as.DNAbin(mat),model=dist_model,as.matrix=FALSE)
    if(!inherits(d,"dist") || any(!is.finite(d))) stop("Invalid distances. Check alignment and distance model.")
    tree <- ape::nj(d)
    if(plot) plotPhylogeny(tree,layout=if(circular) "fan" else "phylogram")
    invisible(tree)
}
