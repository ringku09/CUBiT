# Optional live check. Run with an internet connection and cubit 0.3.0.
library(cubit)
ids <- c("NC_012920.1","NC_001643.1","NC_001645.1","NC_001646.1","NC_002082.1")
records <- get_seq(ids)
genomes <- vapply(fetchNCBI(ids,"fasta"),function(v) unname(v[[1]]),"")
audit <- list()
for(g in c("COX1","CYTB","ND6","ND1")) for(id in ids) {
    held <- records
    hit <- grepl(paste0("[gene=",g,"]"),names(held[[id]]),fixed=TRUE)
    stopifnot(sum(hit)==1)
    original <- held[[id]][hit]
    held[[id]] <- held[[id]][!hit]
    ans <- extractGenes(g,x=held,genomes=genomes,infer_missing=TRUE)
    row <- ans$quality[ans$quality$accession==id,]
    truth <- validateGene(original,names(original),allow_partial=TRUE)$sequence
    same <- !is.na(truth) && identical(ans$inferred_genes$sequence[1],truth)
    audit[[length(audit)+1]] <- data.frame(row,exact_body=same)
}
audit <- do.call(rbind,audit)
print(audit[,c("accession","gene","reference","status","identity","exact_body")])
print(table(audit$status,audit$exact_body))
