library(cubit)
v <- validateTranslation
stopifnot(v("GCUUAA","GCCTAG")$status=="pass",
          !v("GCUUAA","GCCTAG")$same_stop,
          v("GCT","GCTTAG")$status=="stop presence mismatch",
          v("GCT","GCTAAA")$status=="length mismatch",
          v("GCT","GTT")$status=="protein mismatch",
          v("ATATGA","ATGTGG",2)$status=="pass",
          v("ATA","ATG",1)$status=="protein mismatch",
          v("AAA","AAG",11)$same_protein,
          v("AAA","AAG",geneticCode())$same_protein)
for (bad in c("TAA","NNN","GCTG","","GCCTGAGCC"))
    stopifnot(v("GCT",bad)$status=="invalid CDS")
x <- c(a="GCTAAA",b="GGT",c="TTT")
y <- c(b="GGA",c="GGG",a="GCCAAA")
z <- c(c="TTT",b="NNN",a="GCTAAA")
d <- benchmarkOptimization(x,list(A=y,B=z))
stopifnot(identical(d$common,"a"),all(d$summary$passed==2),
          all(d$summary$mean_changed_fraction==c(.5,0)),
          all(d$summary$mean_delta_GC3==c(.5,0)),
          identical(d$details$id,rep(names(x),2)))
bad <- function(x) inherits(try(x,silent=TRUE),"try-error")
stopifnot(bad(v(x,y[-1])),bad(v(x,unname(y))),bad(v(x,setNames(y,c("a","a","b")))),
          bad(benchmarkOptimization(x,list(y))),bad(v(x,y,0)))
e <- benchmarkOptimization(x,list(C=setNames(rep("NNN",3),names(x))))
stopifnot(!length(e$common),is.na(e$summary$mean_delta_GC3))
pdf(NULL)
stopifnot(sum(plotOptimization(d))==6, sum(plotOptimization(e))==3)
dev.off()
