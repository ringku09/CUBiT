# Conservative ungapped projection of an annotated vertebrate mtDNA coding
# body onto a target. Never copy coordinates or missing bases from a donor.
#' Filter donor coding bodies by identity of the donor and sequence quality
#'
#' @details Requires at least 60 unambiguous bases, complete triplets and no table 2
#'   stops.
#' @param references Uniquely named vector of stop-free reference coding bodies for
#'   one gene, in uppercase coding orientation.
#' @param reference Use "auto" or a vector of donor identifiers.
#' @return Named donor sequences that pass the filters.
#' @seealso \code{\link{extractGenes}}, \code{\link{concatenateGenes}},
#'   \code{\link{geneCoverage}}, \code{\link{plotGeneCoverage}}
#' @family gene recovery tools
#' @export
#' @examples
#' donor <- c(ref = paste0("ATG", strrep("GCTGCC", 12)))
#' selectReference(donor)
selectReference <- function(references, reference="auto") {
    if(!is.character(references) || is.null(names(references)) || anyDuplicated(names(references)))
        stop("Supply a uniquely named character vector of reference coding bodies.")
    if(!identical(reference,"auto")) references <- references[intersect(reference,names(references))]
    ok <- vapply(references,function(s) {
        if(is.na(s) || nchar(s)<60L || nchar(s)%%3 || grepl("[^ACGT]",s)) return(FALSE)
        !any(geneticCode(2)[extract_codons(s)]=="*")
    },TRUE)
    references[ok]
}

#' Locate exact donor seeds in target DNA
#' @noRd
.seed_hits <- function(text,ref,n) {
    pos <- unique(round(seq(1L,nchar(ref)-8L,length.out=min(60L,floor(nchar(ref)/6)))))
    starts <- unlist(lapply(pos,function(j) {
        seed <- substr(ref,j,j+8L)
        if(length(unique(strsplit(seed,"")[[1]]))<2) return(integer())
        hits <- gregexpr(seed,text,fixed=TRUE)[[1]]
        hits[hits>0]-j+1L
    }))
    votes <- table(starts[starts>0 & starts<=n])
    as.integer(names(votes)[votes>=2])
}

#' Find a candidate coding body in vertebrate mitochondrial DNA
#'
#' @details Searches both strands with exact nine-base seeds and ungapped
#'   comparisons. Review strand, competing hits and boundaries before accepting a
#'   candidate.
#' @param genome One target mitochondrial DNA string of 60 to 100000 bases.
#' @param references Uniquely named vector of stop-free reference coding bodies for
#'   one gene, in uppercase coding orientation.
#' @param reference Use "auto" or a vector of donor identifiers.
#' @param min_identity Minimum nucleotide identity fraction over the ungapped
#'   comparison.
#' @param circular Allow hits that cross the genome origin.
#' @return A candidate with coordinates, orientation, supporting evidence and
#'   status, or NULL if no hit qualifies.
#' @seealso \code{\link{extractGenes}}, \code{\link{concatenateGenes}},
#'   \code{\link{geneCoverage}}, \code{\link{plotGeneCoverage}}
#' @family gene recovery tools
#' @export
#' @examples
#' donor <- c(ref = paste0("ATG", strrep("GCTGCC", 12)))
#' inferGene(paste0("CCC", donor, "TAA"), donor)
inferGene <- function(genome, references, reference="auto", min_identity=0.75,
                      circular=TRUE) {
    if(length(genome)!=1 || !is.numeric(min_identity) || length(min_identity)!=1 ||
       !is.finite(min_identity) || min_identity<0 || min_identity>1)
        stop("Provide one target and a minimum identity between zero and one.")
    genome <- unname(.dna(genome))
    n <- nchar(genome)
    if(n<60 || n>100000) stop("Recovery expects one mitochondrial genome of 60 to 100000 bases.")
    refs <- selectReference(references,reference)
    aa <- geneticCode(2)
    hits <- list()
    for(strand in c("+","-")) {
        s <- if(strand=="+") genome else reversecomplement(genome)
        text <- if(circular) paste0(s,s) else s
        for(id in names(refs)) {
            ref <- refs[[id]]
            size <- nchar(ref)
            if(size>n) next
            for(i in .seed_hits(text,ref,n)) {
                size <- nchar(ref)
                # Check nearby in-frame stops. Only extend through a length
                # observed in an independent donor, never fill missing bases.
                lengths <- sort(unique(nchar(refs)))
                lengths <- lengths[abs(lengths-size)<=size*.05 & lengths+3<=n]
                stops <- lengths[aa[substring(text,i+lengths,i+lengths+2)] %in% "*"]
                full <- length(stops)>0
                if(full) size <- min(stops)
                q <- substr(text,i,i+size-1)
                if(nchar(q)!=size || grepl("[^ACGT]",q)) next
                span <- min(nchar(ref),size)
                nt <- mean(strsplit(substr(q,1,span),"")[[1]]==strsplit(substr(ref,1,span),"")[[1]])
                if(nt<min_identity) next
                protein <- aa[extract_codons(q)]
                if(any(protein=="*")) next
                jj <- seq.int(2L,span/3)
                pid <- mean(protein[jj]==aa[extract_codons(ref)][jj])
                if(pid<0.80) next
                start_ok <- substr(q,1,3) %in% c("ATG","ATA","ATT","ATC","GTG")
                j <- (i+size-2)%%n+1
                hits[[length(hits)+1L]] <- data.frame(reference=id,strand=strand,
                    start=if(strand=="+") i else n-j+1,
                    end=if(strand=="+") j else n-i+1,
                    identity=nt,coverage=span/nchar(ref),protein_identity=pid,
                    start_ok=start_ok,stop_confirmed=full,sequence=q,
                    stringsAsFactors=FALSE)
            }
        }
    }
    if(!length(hits)) return(NULL)
    d <- do.call(rbind,hits)
    d <- d[order(-d$identity,-d$protein_identity,d$reference),,drop=FALSE]
    best <- d[1,,drop=FALSE]
    # Alternative lengths at the same start are boundary disagreements.
    near <- d[d$identity>=best$identity-0.02,,drop=FALSE]
    best$ambiguous <- any(near$strand!=best$strand | near$start!=best$start | near$end!=best$end)
    best$status <- if(best$ambiguous) "ambiguous" else if(!best$start_ok || !best$stop_confirmed)
        "uncertain boundary" else "review"
    best
}

# Compare immediate annotated CDS neighbours in genomic order on the circle.
#' Identify the neighbouring annotated genes
#' @noRd
.flanks <- function(d,gene,pos) {
    if(is.null(d) || is.na(pos)) return(NULL)
    a <- d[!is.na(d$start) & nzchar(d$gene) & d$gene!=gene,,drop=FALSE]
    if(nrow(a)<2L) return(NULL)
    a <- a[order(a$start),]
    i <- sum(a$start<pos)
    c(a$gene[if(i) i else nrow(a)],a$gene[if(i==nrow(a)) 1L else i+1L])
}
