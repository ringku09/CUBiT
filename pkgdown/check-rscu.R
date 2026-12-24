# Run with Rscript pkgdown/check-rscu.R [path-to-RSCUcaller-checkout]
# If a trusted source checkout is supplied, use the two RSCU functions directly
# so a calculation test does not depend on the entire graphics package stack.
library(cubit)
args <- commandArgs(trailingOnly=TRUE)
if(length(args)) {
    path <- file.path(args[1],"R","get_RSCU_other.R")
    code <- readLines(path,warn=FALSE)
    code <- sub("RSCUcaller::get_codon_table","get_codon_table",code,fixed=TRUE)
    env <- new.env()
    for(expr in parse(text=code)) {
        if(is.call(expr) && identical(expr[[1]],as.name("<-")) &&
           as.character(expr[[2]]) %in% c("calculate_rscu","get_codon_table")) eval(expr,env)
    }
    calc <- env$calculate_rscu
} else calc <- RSCUcaller::calculate_rscu
set.seed(14)
for(k in c(1,2)) {
    aa <- geneticCode(k)
    for(i in 1:20) {
        s <- paste0(paste(sample(names(aa)[aa!="*"],150,TRUE),collapse=""),"TAA")
        d <- calc(s,codon_table_id=k,pseudo_count=1)
        r <- get_rscu(s,code=k,pseudocount=1,include_stops=TRUE)
        stopifnot(nrow(d)==64, max(abs(d$RSCU-r[1,toupper(d$codon)]))<1e-10)
    }
}
message("40 sequences and 2,560 RSCU values passed.")
