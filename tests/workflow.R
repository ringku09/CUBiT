library(cubit)
gb <- c("LOCUS       SAMPLE 9 bp DNA","VERSION     SAMPLE.1","     CDS             1..9",
        '                     /gene="ND1"',"                     /transl_table=2","ORIGIN",
        "        1 atggcctaa","//")
d <- readGenBank(records=list(gb))
stopifnot(detectGeneticCode(d)==2,compareAnnotations(d,d)$status=="same",
          inherits(try(cubit(d,code=1,genes="ND1"),silent=TRUE),"try-error"),
          cubit(d,genes="ND1")$gene_summary$strand=="+")
v <- prepareCDS(c(a="ATGGCCT",b="ATGNNNGCC"),incomplete="trim",ambiguous="omit_codon")
stopifnot(all(v$sequences=="ATGGCC"),v$quality$trimmed[1]==1,
          v$quality$omitted_codons[2]==1,get_p2("AACTTT",TRUE)$WWC==1)
aa <- geneticCode(2)
s <- paste(rep(names(aa)[aa!="*"],2),collapse="")
set.seed(22)
a <- cubit(c(a=s,b=s),code=2,statistical_tests=TRUE,sensitivity=TRUE,B=9)
stopifnot(all(a$sensitivity$sun==60),all(expectedENC(a,B=9)$method=="simulate"),
          all(calculateCAI(s,code=2)==1),calculateCAI("GCC","GCT")==0,
          calculateCAI("GCC","GCT",pseudocount=1)==0.5,
          all(codonPreference(a)$high==0),nrow(strandAnalysis(a,c("+","-")))==8)
tmp <- tempfile()
stopifnot(all(file.exists(exportCUB(a,tmp))),file.exists(cubitReport(a,tempfile())),
          inherits(try(exportCUB(a,tmp),silent=TRUE),"try-error"))
pdf(NULL)
w <- plotGenome(sequence="ACGTAC",layout="circular",window=3,step=1)$bins
dev.off()
stopifnot(nrow(w)==6,w$GC[6]==2/3,w$skew[6]==-1)
