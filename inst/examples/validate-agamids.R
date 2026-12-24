library(cubit)
# Supply the directory of archived <accession>.gb files as the first argument.
args <- commandArgs(trailingOnly=TRUE)
ids <- c("AB266452",
         "KR092427",
         "MZ359215",
         "NC_053755",
         "PP003926",
         "NC_009421",
         "NC_039541",
         "NC_056342",
         "MW788326",
         "KY073263",
         "NC_014178",
         "AB537554",
         "AB537555",
         "NC_014179",
         "NC_024179",
         "AB537553",
         "NC_029186",
         "NC_020340",
         "KJ630904",
         "NC_026454",
         "NC_025640",
         "NC_024875",
         "NC_025639",
         "NC_057209",
         "KC578685",
         "NC_022719",
         "NC_024612",
         "KJ551842",
         "NC_024654",
         "NC_006922",
         "NC_039453",
         "AB262447",
         "NC_014182",
         "NC_008065")
read_ids <- function(i) readGenBank(file.path(args[1],paste0(i,".gb")))
d <- read_ids(ids)
set.seed(42)
a <- cubit(d,genes="all",code="auto",statistical_tests=TRUE,sensitivity=TRUE,B=99)
print(table(a$quality$status))
stopifnot(nrow(a$quality)==442,nrow(a$gene_summary)==431,length(a$retained)==29,
          all(Reduce("+",lapply(a$separate,function(z) z$counts))==a$concatenated$counts))
pairs <- c(NC_009421="EF090421",NC_014178="AB475096",NC_014179="AB476400",NC_006922="AB166795")
changes <- vapply(names(pairs),function(id)
    sum(compareAnnotations(read_ids(id),read_ids(pairs[[id]]))$status!="same"),0)
print(changes)
stopifnot(sum(changes)==7)
pdf(NULL)
w <- plotGenome(sequence=unname(d$genomes["AB262447.2"]),layout="circular",window=500,step=1)$bins
dev.off()
stopifnot(nrow(w)==16560)
if(length(args)>1) {
    ref <- read.csv(args[2])
    stopifnot(all(w$start==ref$start),max(abs(w$GC-ref$GC))<1e-12,
              max(abs(w$skew-ref$skew))<1e-12)
}
stopifnot(all(file.exists(exportCUB(a,tempfile()))),file.exists(cubitReport(a,tempfile())))
message("All checks passed.")
