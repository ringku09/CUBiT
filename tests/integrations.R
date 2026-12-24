library(cubit)
set.seed(105)
aa <- geneticCode()
sense <- names(aa)[aa!="*"]
dna <- setNames(replicate(20,paste(sample(sense,500,TRUE),collapse="")),letters[1:20])
m <- codonCounts(dna)
same <- function(x,y) stopifnot(isTRUE(all.equal(unname(x),unname(y),tolerance=1e-10)))
if(requireNamespace("cubar",quietly=TRUE)) {
    cf <- cubar::count_codons(dna)
    same(m,cf[,colnames(m)])
    same(get_GC4d(m),cubar::get_gc4d(cf))
    same(get_ENC(dna,method="sun"),cubar::get_enc(cf))
    same(get_Fop(m,c("GCT","TTT")),cubar::get_fop(cf,c("GCT","TTT")))
    tr <- trnaProfile(cubar::yeast_trna_gcn,plot=TRUE)
    pdf(NULL)
    print(tr$plot)
    dev.off()
    same(get_tAI(m,tr$weights),cubar::get_tai(cf,tr$weights))
    score <- setNames(seq_along(dna),names(dna))
    z <- codonStability(m,score)
    other <- cubar::est_csc(dna,data.frame(gene_id=names(score),half_life=score))
    same(z$CSC[other$codon],other$csc)
    same(z$CSCg,cubar::get_cscg(cf,other))
    stopifnot(nrow(codonAssociations(m,score))==61,
              length(codonDeviation(m,setNames(rep(1,61),colnames(m))))==20)
}
if(requireNamespace("coRdon",quietly=TRUE)) {
    k <- c("MILC","B","ENCprime","MCB","ENC","SCUO","MELP","E","GCB","CAI","Fop")
    a <- coRdonIndices(m,k,reference=letters[1:5])
    stopifnot(identical(names(a),k),all(vapply(a,NROW,0L)==20))
    cf <- matrix(0L,nrow(m),64,dimnames=list(rownames(m),sort(names(aa))))
    cf[,colnames(m)] <- m
    same(a$ENC,coRdon::ENC(coRdon::codonTable(cf),alt.init=FALSE,stop.rm=TRUE))
}
if(requireNamespace("coRdon",quietly=TRUE)) {
    ann <- setNames(rep(c("K00001","K00002"),each=10),names(dna))
    obj <- coRdonTable(m,KO=rev(ann))
    stopifnot(all(coRdon::getKO(obj)==ann))
    z <- annotatedEnrichment(ann,setNames(1:20,names(dna)),c(5,12),plot=TRUE)
    stopifnot(nrow(z$matrix)==2)
    pdf(NULL)
    print(z$plot)
    dev.off()
    stopifnot(length(coRdonIndices(m,"ENC",alt_init=TRUE)$ENC)==20)
}
