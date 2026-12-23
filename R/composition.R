# Undefined ratios are returned as NA.
.ratio <- function(a,b) { r <- a/b; r[!is.finite(r)] <- NA_real_; r }

nucl_freq <- function(x) {
    x <- .dna(x)
    t(vapply(x,function(s){
        a <- strsplit(s,"")[[1]]
        if(!length(a)||any(!a %in% c("A","C","G","T"))) stop("Use unambiguous DNA.")
        f <- table(factor(a,levels=c("A","C","G","T")))/length(a)
        stats::setNames(as.numeric(f),names(f))
    },numeric(4)))
}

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

get_pr2 <- function(seq_list) {
    x <- .dna(seq_list)
    f <- nucl_freq(vapply(x,function(s)paste(substr(extract_codons(s),3,3),collapse=""),""))
    data.frame(Gene=names(x),A3_AT3=.ratio(f[,"A"],f[,"A"]+f[,"T"]),
               G3_GC3=.ratio(f[,"G"],f[,"G"]+f[,"C"]),row.names=NULL)
}
get_p2 <- function(sequence) {
    vapply(.dna(sequence),function(s){
        a <- extract_codons(s)
        .ratio(sum(grepl("^([AT]{2}C|[GC]{2}T)$",a)),sum(grepl("^([AT]{2}|[GC]{2})[CT]$",a)))
    },0.0)
}
get_neutral <- function(seqs) stats::lm(GC12~GC3,data=composition(seqs))

seq_pos3 <- function(sequence,pos=3,frame=0) {
    if(length(sequence)!=1 || !pos %in% 1:3 || !frame %in% 0:2) stop("Check position and frame.")
    s <- strsplit(.dna(sequence),"")[[1]]
    if(pos+frame>length(s)) return(character())
    s[seq(pos+frame,length(s),3)]
}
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
get_component <- function(seqs) composition(seqs)
com3_seqs <- function(seqs) lapply(seqs,get_com3)
pr2_seqs <- function(seqs) lapply(seqs,get_pr2)
