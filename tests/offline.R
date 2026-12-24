library(cubit)
options(warn=2)
d <- tempfile()
writeLines(c(">one","GCC","GCTTAA",">two","GCTGCT",">bad","ACTN"),d)
x <- cubit(file=d,invalid="exclude")
stopifnot(nrow(x$quality)==3,nrow(x$summary)==2,all(rowSums(x$counts)==2),
          x$rscu[1,"GCT"]==2,x$rscu[2,"GCT"]==4,x$summary$SCUO[1]==.5)
stopifnot(validateCDS("ATGTGAGCC",1)$status=="internal stop",
          validateCDS("ATGTGAGCC",2)$status=="ok",
          validateCDS("ATGAGAGCC",2)$status=="internal stop",
          reversecomplement("CCAT")=="ATGG",get_p2("AACTTT")==.5)
stopifnot(isTRUE(all.equal(unname(compute_MAF(c(2,2,1,1))),.25)))
a <- geneticCode()
s <- paste(rep(names(a)[a!="*"],2),collapse="")
stopifnot(get_ENC(s)==61,all(get_rscu(s)==1),get_cai.enc(c(s,s),1)$CAI[1]==1)
z <- cbind(a=1:8,b=c(8:1),c=c(1:4,4:1))
set.seed(12)
b <- indexStability(z,30)
stopifnot(nrow(b)==3,b$rho[1]==-1,nrow(compareGroups(z,rep(1:2,4)))==3,
          max(abs(as.matrix(aitchison(z))-as.matrix(dist(ilrTransform(z)))))<1e-8,
          nrow(codonCOA(z)$rows)==8)
pdf(NULL)
for(k in c("linear","circular","genomewide","comparative","ideogram"))
    stopifnot(demoGenome(k)$layout==k)
plotPR2(x$summary)
plotRSCU(x$rscu)
plotNetwork(z)
plotStability(b)
plotComposition(x$summary)
plotPCA(z)
plotCOA(z)
plotConcordance(z)
dev.off()
stopifnot(rscu2p2(rusc_seq("AACTTT"))$P2==.5)
stopifnot(ncol(codonCounts("GCC",code=2))==60)
stopifnot(is.na(get_ENC("GCC")))

stopifnot(identical(cubit(x=c(a="GCCGCT")), CUBiT(x=c(a="GCCGCT"))),
          identical(cubit(file=d,invalid="exclude"),x),
          "cubit" %in% getNamespaceExports("cubit"))
