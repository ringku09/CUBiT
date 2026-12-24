library(cubit)
fails <- function(x) stopifnot(inherits(try(force(x),silent=TRUE),"try-error"))
dna <- c(a="GCTGCT",b="GCCGCT",c="GCCGCC",d="GCGGCC")
m <- codonCounts(dna)
stopifnot(get_GC4d("CTCCTACGGCGA")==0.5,is.na(get_GC4d("TTT")),
          all(aminoAcidUsage(dna)[,"A"]==1),
          aminoAcidUsage("TGATGG",2,FALSE)[,"W"]==2,
          get_Fop("ATGGCTGCC","GCC")==0.5,
          is.na(get_Fop("ATG","GCC")),
          get_rscu("GCTTAA",include_stops=TRUE)["seq1","TAA"]==3,
          get_rscu("GCT",pseudocount=1)[1,"GCT"]==1.6)
w <- setNames(rep(1,61),colnames(m))
w["GCT"] <- 0.25
stopifnot(get_tAI(m,w)["b"]==0.5)
fails(get_tAI(m,w[-1]))
fails(get_Fop(m,"ATG"))
z <- weightedRSCU(dna[1:2],c(b=2,a=1))
stopifnot(z$count[z$codon=="GCT"]==4)
fails(weightedRSCU(dna,c(a=2,b=1)))
stopifnot(codonStability(dna[1:3],c(b=2,c=3,a=1))$CSC["GCC"]>0.999)
custom <- geneticCode()
custom["TGA"] <- "W"
a <- cubit(c(one="ATGTGAGCC",two="ATGTGGGCT"),code=custom)
stopifnot(a$amino_acids[1,"W"]==1/3,ncol(a$counts)==62,
          get_rscu("TGA",custom)[1,"TGA"]==2)
fails(geneticCode(custom[-2]))
fails(expectedENC(a,method="wright"))
if(requireNamespace("Biostrings",quietly=TRUE)) {
    for(k in Biostrings::GENETIC_CODE_TABLE$id) {
        table <- geneticCode(k)
        stopifnot(all(table==Biostrings::getGeneticCode(k)[names(table)]))
    }
}
t <- codonWindows("ATGGCTGCCTTTTAA",2,FUN=function(s) nchar(s))
stopifnot(identical(as.numeric(t$start),c(1,4,7)),all(t$score==6),max(t$end)==12)
suppressWarnings(fails(codonWindows("ATG",2)))
g <- rep(1:2,each=2)
cmp <- compareRSCU(m,g)
stopifnot(cmp$means[1,"GCT"]==3,nrow(cmp$tests)==4,
          nrow(rscuPCA(m)$x)==4,nrow(compareRSCU(rbind(m,e=m[1,],f=m[2,]),rep(1:3,each=2))$means)==3)
p <- codonSetTest(m,g)
stopifnot(p$p[p$codon=="GCT"]==stats::fisher.test(matrix(c(3,0,1,4),2))$p.value)
e <- geneSetEnrichment(c("a","b"),list(one=c("a","b"),two="c"),letters[1:5])
stopifnot(abs(e$p[1]-0.1)<1e-12)
pdf(NULL)
plotCodonWindows(t)
for(s in c("box","histogram","scatter")) plotRSCUDistribution(cmp,"GCT",s)
plotEnrichment(e)
dev.off()
