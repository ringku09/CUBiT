# Undefined ratios are returned as NA.
#' Replace nonfinite quotients with missing values
#' @noRd
.ratio <- function(a,b) { r <- a/b; r[!is.finite(r)] <- NA_real_; r }

#' Return A, C, G and T fractions
#'
#' @param x Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @return A matrix with samples in rows and base fractions in columns.
#' @seealso \code{\link{strandAnalysis}}, \code{\link{composition}},
#'   \code{\link{get_component}}, \code{\link{plotComposition}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' nucl_freq(dna)
nucl_freq <- function(x) {
    x <- .dna(x)
    t(vapply(x,function(s){
        a <- strsplit(s,"")[[1]]
        if(!length(a)||any(!a %in% c("A","C","G","T"))) stop("Use unambiguous DNA.")
        f <- table(factor(a,levels=c("A","C","G","T")))/length(a)
        stats::setNames(as.numeric(f),names(f))
    },numeric(4)))
}

#' Compare adjacent pair frequencies with marginal expectations
#'
#' @param x Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @return A matrix with one observed-to-expected ratio per dinucleotide and
#'   sequence.
#' @seealso \code{\link{nucl_freq}}, \code{\link{composition}},
#'   \code{\link{get_pr2}}, \code{\link{get_p2}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' dinucl_oddratio(dna)
dinucl_oddratio <- function(x) {
    x <- .dna(x)
    freq <- nucl_freq(x)
    pairs <- as.vector(outer(colnames(freq),colnames(freq),paste0))
    m <- t(vapply(x,function(s){
        if(nchar(s)<2) return(rep(NA_real_,16))
        i <- seq_len(nchar(s)-1)
        tabulate(match(substring(s,i,i+1),pairs),16)/length(i)
    },numeric(16)))
    colnames(m) <- pairs
    .ratio(m,freq[,substr(pairs,1,1),drop=FALSE]*freq[,substr(pairs,2,2),drop=FALSE])
}

#' Calculate base fractions, GC by position and compositional skew
#'
#' @param x Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @return A table of IDs, lengths, base fractions, positional GC and skews.
#' @seealso \code{\link{strandAnalysis}}, \code{\link{get_component}},
#'   \code{\link{nucl_freq}}, \code{\link{plotComposition}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' composition(dna)
composition <- function(x) {
    x <- .dna(x)
    n <- nucl_freq(x)
    if(any(nchar(x)%%3!=0)) stop("Position-specific composition requires complete triplets.")
    gc <- function(i) vapply(x,function(s) {
        k <- seq(i,nchar(s),3)
        mean(substring(s,k,k) %in% c("C","G"))
    },0.0)
    data.frame(id=names(x),bp=nchar(x),n,GC=n[,"G"]+n[,"C"],GC1=gc(1),GC2=gc(2),
               GC3=gc(3),GC12=(gc(1)+gc(2))/2,
               GCskew=.ratio(n[,"G"]-n[,"C"],n[,"G"]+n[,"C"]),
               ATskew=.ratio(n[,"A"]-n[,"T"],n[,"A"]+n[,"T"]),row.names=NULL)
}

#' Calculate third-position A and G ratios for parity plots
#'
#' @details All third positions contribute. Use pr2Test() for a fourfold-only test.
#' @param seq_list Named sequences.
#' @return A table of sequence IDs, A3/(A3+T3) and G3/(G3+C3).
#' @seealso \code{\link{plotPR2}}, \code{\link{pr2_seqs}}, \code{\link{pr2Test}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' get_pr2(dna)
get_pr2 <- function(seq_list) {
    x <- .dna(seq_list)
    f <- nucl_freq(vapply(x,function(s)paste(substr(extract_codons(s),3,3),collapse=""),""))
    data.frame(Gene=names(x),A3_AT3=.ratio(f[,"A"],f[,"A"]+f[,"T"]),
               G3_GC3=.ratio(f[,"G"],f[,"G"]+f[,"C"]),row.names=NULL)
}
#' Calculate the P2 statistic from triplet frequencies
#'
#' @details P2 = (WWC + SST) / (WWY + SSY), where W means A or T, S means G or C and
#'   Y means C or T. A zero denominator gives NA.
#' @param sequence Character vector of in-frame coding sequences in coding
#'   orientation. Unique names identify samples.
#' @param details Return codon counts with the P2 statistic.
#' @return A named vector or, with details enabled, a table of counts and P2.
#' @seealso \code{\link{p2Components}}, \code{\link{rscu2p2}}, \code{\link{plotP2}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' get_p2(dna)
get_p2 <- function(sequence,details=FALSE) {
    d <- p2Components(sequence)
    if(details) d else stats::setNames(d$P2,d$id)
}
#' Regress GC12 on GC3 across sequences
#'
#' @details The fitted slope describes association. It does not partition mutation
#'   and selection into percentages.
#' @param seqs Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @return An lm regression fit with GC12 as response and GC3 as predictor.
#' @seealso \code{\link{plotNeutrality}}, \code{\link{neutralityTest}}
#' @family sequence composition tools
#' @export
#' @examples
#' set.seed(12)
#' aa <- geneticCode()
#' sense <- names(aa)[aa != "*"]
#' dna <- setNames(replicate(8, paste(sample(sense, 200, TRUE), collapse = "")),
#'                 letters[1:8])
#' get_neutral(dna)
get_neutral <- function(seqs) stats::lm(GC12~GC3,data=composition(seqs))

#' Extract bases at one codon position and frame offset
#'
#' @param sequence One DNA sequence in coding orientation.
#' @param pos Position 1 to 3.
#' @param frame Offset of 0, 1 or 2.
#' @return A character vector of bases at the selected positions.
#' @seealso \code{\link{nucl_freq}}, \code{\link{dinucl_oddratio}},
#'   \code{\link{composition}}, \code{\link{get_pr2}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' seq_pos3(dna[1])
seq_pos3 <- function(sequence,pos=3,frame=0) {
    if(length(sequence)!=1 || !pos %in% 1:3 || !frame %in% 0:2) stop("Check position and frame.")
    s <- strsplit(.dna(sequence),"")[[1]]
    if(pos+frame>length(s)) return(character())
    s[seq(pos+frame,length(s),3)]
}
#' Count bases at third codon positions
#'
#' @param sequence One DNA sequence in coding orientation.
#' @return A list of single-base and combined AT and GC counts at third positions.
#' @seealso \code{\link{nucl_freq}}, \code{\link{dinucl_oddratio}},
#'   \code{\link{composition}}, \code{\link{get_pr2}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' atgc_npos3(dna[1])
atgc_npos3 <- function(sequence) {
  ntide <- seq_pos3(sequence, pos=3)
  A3 <- sum(ntide == "A")
  T3 <- sum(ntide == "T")
  G3 <- sum(ntide == "G")
  C3 <- sum(ntide == "C")
  AT3 <- sum(ntide == "A" | ntide == "T")
  GC3 <- sum(ntide == "G" | ntide == "C")
  return(list(A3 = A3, T3 = T3, G3 = G3, C3 = C3, AT3 = AT3, GC3 = GC3))
}

#' Calculate base percentages at third positions
#'
#' @param seq_list Named sequences.
#' @return A table of third-position percentages by sequence.
#' @seealso \code{\link{nucl_freq}}, \code{\link{dinucl_oddratio}},
#'   \code{\link{composition}}, \code{\link{get_pr2}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' get_com3(dna)
get_com3 <- function(seq_list) {
  atgc_cnt <- sapply(seq_list, atgc_npos3)
  A3 <- unlist(atgc_cnt[1,])
  T3 <- unlist(atgc_cnt[2,])
  G3 <- unlist(atgc_cnt[3,])
  C3 <- unlist(atgc_cnt[4,])
  AT3 <- unlist(atgc_cnt[5,])
  GC3 <- unlist(atgc_cnt[6,])
  pos3_len <- A3 + T3 + G3 + C3
  A3_pct <- A3 / pos3_len *100
  T3_pct <- T3 / pos3_len *100
  G3_pct <- G3 / pos3_len *100
  C3_pct <- C3 / pos3_len *100
  AT3_pct <- AT3 / pos3_len *100
  GC3_pct <- GC3 / pos3_len *100
  return(data.frame(A3 = A3_pct, T3 = T3_pct, G3 = G3_pct, 
                    C3 = C3_pct, AT3 = AT3_pct, GC3 = GC3_pct ))
}
#' Return a sequence composition table
#'
#' @param seqs Character vector of in-frame coding sequences in coding orientation.
#'   Unique names identify samples.
#' @return The data frame returned by composition().
#' @seealso \code{\link{strandAnalysis}}, \code{\link{composition}},
#'   \code{\link{nucl_freq}}, \code{\link{plotComposition}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' get_component(dna)
get_component <- function(seqs) composition(seqs)
#' Summarize third-position composition by group
#'
#' @param seqs List of coding sequence vectors, one vector per group.
#' @return A list of third-position base percentages in input group order.
#' @seealso \code{\link{nucl_freq}}, \code{\link{dinucl_oddratio}},
#'   \code{\link{composition}}, \code{\link{get_pr2}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' com3_seqs(list(group1 = dna, group2 = rev(dna)))
com3_seqs <- function(seqs) lapply(seqs,get_com3)
#' Calculate parity ratios for each sequence group
#'
#' @param seqs List of coding sequence vectors, one vector per group.
#' @return A list of parity ratio tables in input group order.
#' @seealso \code{\link{plotPR2}}, \code{\link{get_pr2}}, \code{\link{pr2Test}}
#' @family sequence composition tools
#' @export
#' @examples
#' dna <- c(a = "ATGGCTAAC", b = "ATGGCCTTT", c = "ATGGCGTTC")
#' pr2_seqs(list(group1 = dna, group2 = rev(dna)))
pr2_seqs <- function(seqs) lapply(seqs,get_pr2)
