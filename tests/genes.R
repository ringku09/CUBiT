library(cubit)
stopifnot(length(unique(geneDictionary()$gene))==13,
  identical(normalizeGene(c("COI","co-1","mt-co1","cytb","COB","nad4l")),
            c("COX1","COX1","COX1","CYTB","CYTB","ND4L")),
  normalizeGene("COI","other")=="COI",
  matchGene("COI","cytochrome b")$method=="conflict",
  matchGene("",synonym="COI; MTCO1")$gene=="COX1",
  matchGene("",product="Cytochrome c oxidase subunit I")$gene=="COX1",
  matchGene("coi",gene_matching="exact")$gene=="coi")
a <- list(one=c(nad1="ATGGCTTAA",cytb="ATGCCCTAG",COI="ATGACAAGA"),
          two=c(COX1="ATGACCTAA",ND1="ATGGCGTAA",COB="ATGCCTTAG"))
y <- cubit(a,code=2,genes=c("ND1","cytb","COI"))
stopifnot(y$combined_sequence["one"]=="ATGGCTATGCCCATGACA",
          all(Reduce("+",lapply(y$separate,function(z) z$counts))==y$concatenated$counts),
          identical(y$gene_coverage,geneCoverage(y)),
          identical(y$retained,names(a)))
stopifnot(validateGene("ATGGCTTA","[transl_except=(pos:7..8,aa:TERM)]")$sequence=="ATGGCT",
          validateGene("ATGGCTTA")$status!="ok",
          validateGene("ATGTAGGCT")$status!="ok",
          validateGene("ATGGCT","[partial=5']")$status!="ok")
bad <- list(a=c(COI="ATGGCC",CO1="ATGGCG"),b=c(ND2="ATGACC"))
stopifnot(identical(extractGenes("COX1",x=bad)$qc$status,c("duplicate","missing")))
fa <- tempfile()
writeLines(c(">a [accession=A] [protein=cytochrome b]","ATGGCTTAA",
             ">b [accession=B] [gene=COB]","ATGGCGTAA"),fa)
stopifnot(identical(extractGenes("CYTB",file=fa)$retained,c("A","B")))
unlink(fa)
set.seed(103)
body <- paste0("ATG",paste(sample(c("GCC","TGA","GTT","TTC","AAT","CAA"),50,TRUE),collapse=""))
target <- paste0("TTCCC",body,"TAAGTACCC")
donor <- c(donor=body)
r <- inferGene(target,donor)
stopifnot(r$status=="review",r$start==6,r$sequence==body,
          inferGene(reversecomplement(target),donor)$strand=="-",
          inferGene(paste0(target,target),donor)$status=="ambiguous",
          is.null(inferGene(strrep("C",200),donor)))
rot <- paste0(substring(target,33),substr(target,1,32))
wrap <- inferGene(rot,donor)
stopifnot(wrap$start>wrap$end,wrap$sequence==body,is.null(inferGene(rot,donor,circular=FALSE)))
ref <- list(donor=c(COI=paste0(body,"TAA")))
p <- extractGenes("COI",genomes=c(test=target),reference=ref,infer_missing=TRUE)
stopifnot(!length(p$retained),p$inferred_genes$status=="review")
ok <- cubit(genes="COI",code=2,genomes=c(test=target),reference=ref,
            infer_missing=TRUE,approved="test:COX1")
stopifnot(ok$combined_sequence[[1]]==body)
pdf(NULL)
plotGeneCoverage(y)
dev.off()
