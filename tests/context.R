library(cubit)
bad <- function(x) inherits(try(x,silent=TRUE),"try-error")
s <- c(a="GCTGCCGCTTAA",b="TTT",c="GCCGCC")
m <- codonPairCounts(s)
stopifnot(sum(m)==3, m["GCT","GCC"]==1, m["GCC","GCT"]==1,
          m["GCC","GCC"]==1, m["GCT","TTT"]==0,
          codonPairCounts(s,lag=2)["GCT","GCT"]==1,
          sum(codonPairCounts("TGAATG",code=2))==1)
d <- codonPairBias(s)
stopifnot(sum(d$expected)==3,all(is.na(codonPairBias("GCC")$log2_ratio)),
          abs(d$expected[d$upstream=="GCC" & d$downstream=="GCC"]-4/3)<1e-10,
          bad(codonPairCounts("TAAGCT")),bad(codonPairCounts(s,lag=0)))
f <- dinucleotideByFrame(s)
stopifnot(all(tapply(f$count,f$frame,sum)==c(6,6,3)),
          f$count[f$frame=="31"&f$pair=="TG"]==1)
pdf(NULL)
stopifnot(nrow(plotCodonPairs(s))==2,nrow(plotCodonPairs("GCTGCT"))==1)
dev.off()
stopifnot(isTRUE(all.equal(unname(get_CBI(s,"GCT")),c(5/9,NA,-1/3))),
          get_CBI("GCTGCC",c("GCT","GCC"))==1,
          is.na(get_CBI("TTT",c("TTT","TTC"))),
          bad(get_CBI("GCC","ATG")),bad(get_CBI("GCC","TAG")))
cl <- clusterCodons(s)
stopifnot(length(unique(cl$group))==2,bad(clusterCodons(s,k=4)))
set.seed(10)
ci <- bootstrapCUB(c(1,3,8,NA),unit=c("a","a","b","c"),B=200)
stopifnot(ci$estimate==5,ci$units==2,ci$excluded==1,ci$lower==2,ci$upper==8,
          bad(bootstrapCUB(c(NA,3))))
samples <- list(A=c(x1="GCTGCC",y="TTTTAA"),B=c(X="GCT",Y="TTC"))
g <- genomeCUB(c(samples,list(C=c(z="NNN"))),code=11)
stopifnot(all(g$summary$passed==c(2,2,0)),is.na(g$summary$GC3[3]),
          g$summary$GC3[1]==1/3, sum(g$counts[1,])==3, nrow(g$quality)==5)
p <- sharedGenePanel(samples,code=11,aliases=c(x1="X"))
stopifnot(identical(p$genes,c("X","Y")),length(p$analysis$retained)==2)
a <- list(A=c("id [gene=x1] [transl_table=11]"="GCT","id2 [gene=X]"="GCC"),
          B=c(x="GCC"))
p <- suppressWarnings(sharedGenePanel(a,code=11,aliases=c(x1="X")))
stopifnot(sum(p$mapping$duplicate)==2,p$analysis$quality$status[1]=="duplicate",
          bad(genomeCUB(a,code=1)),bad(sharedGenePanel(samples,code=1,aliases=c(x="a",a="b"))))
tmp <- tempfile()
writeLines(c(">z [gene=x]", "GCTGCC", ">y [gene=y]", "TAA"),tmp)
stopifnot(genomeCUB(file=tmp,code=1)$summary$passed==1)
unlink(tmp)
