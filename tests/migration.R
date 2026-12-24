library(cubit)
m <- read.delim(system.file("MIGRATION.txt",package="cubit"),skip=6,sep="|",header=FALSE,strip.white=TRUE)
stopifnot(length(unique(m$V2))==67L, all(m$V2 %in% getNamespaceExports("cubit")))
stopifnot(extract_codon_region("CATGCTAACCTAA")=="ATGCTAACCTAA",
          extract_codon_region("ATGTGATAA",2)=="ATGTGATAA",
          extract_codon_region("ATGTGATAA",1)=="ATGTGA",
          is.null(extract_codon_region("ATGAAA")))
set.seed(11)
stopifnot(nchar(generate_random_dna(7,7))==7,sim_dna(0)=="",nchar(sim_dna(10))==10)
ref <- data.frame(Gene=c("A","B"),Start=c("ATG","ATA"),End=c("TAG","TAA"))
stopifnot(all(is.na(fill_emtdf(data.frame(),ref)$Start)),
          reshape_codon(ref,"S")$B_End=="TAA")
b <- c("A","B","C","D")
stopifnot(getResult(b,list(x=c("C","D","A","B")))$rs$x==0,
          getResult(b,list(x=rev(b)))$rs$x==8,
          getResult(b,list(">x",c("2",b)))$cnt==2)
records <- list(a=c("[gene=A]"="AAA","[gene=B]"="CCC"),b=c("[gene=B]"="GGG"))
bygene <- getFromNamespace(".by_gene","cubit")(records,FALSE)
stopifnot(is.na(bygene$A["b"]),bygene$B["b"]=="GGG")
pts <- data.frame(X1=0,Y1=0,Z1=0,X2=3,Y2=0,Z2=0,X3=0,Y3=4,Z3=0)
v <- compute_geom_features(pts)
stopifnot(v$D23==5,v$Area_123==6,v$A_213==90,
          identical(v[1:3],compute_pairwise_distances(pts)),
          abs(sum(compute_angles_only(pts))-180)<1e-8,
          compute_triangle_areas_only(pts)[1,1]==6)
pts$X2 <- 0
stopifnot(is.na(compute_angles_only(pts)$A_213))
pdf(NULL)
if(requireNamespace("ape",quietly=TRUE)) {
    seqs <- c(a="ACGTACGTACGT",b="ACGTACGTACGA",c="ACGTACGCACGA",d="ACGTACGCACGT")
    tr <- get_tree(seqs,"none")
    stopifnot(inherits(tr,"phylo"),setequal(tr$tip.label,names(seqs)))
    if(nzchar(Sys.which("clustalw"))) stopifnot(inherits(get_tree(seqs,plot=FALSE),"phylo"))
}
x <- matrix(1:8,2,dimnames=list(c("g1","g2"),paste0("s",1:4)))
a <- data.frame(compound=rep(c("a","b"),each=2),dose="High",time="24 hr",sample_id=colnames(x))
groups <- list(A="a",B="b")
if(requireNamespace("ggplot2",quietly=TRUE)) {
    d <- rusc_seq("GCTGCCGCA")
    p <- rscu_plot3(d)
    stopifnot(!is.null(com_legend(p)),!is.null(common_legend(p)))
    for(s in list(scale_fill_Publication2,scale_colour_Publication,scale_colour_Publication2,scale_colour_Publication3))
        stopifnot(inherits(s(),"Scale"))
    if(requireNamespace("patchwork",quietly=TRUE)) {
        print(rscu_plot2(d))
        print(gene_heatmap(groups,expr_data=x,attr_data=a,probe_id="g1"))
    }
}
if(requireNamespace("pheatmap",quietly=TRUE)) {
    h <- tgx_heatmap(groups,x,a,c("g1","g2"),silent=TRUE)
    stopifnot(inherits(h,"pheatmap"))
}
dev.off()
