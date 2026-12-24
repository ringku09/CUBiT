.gg <- function() {
    if(!requireNamespace("ggplot2",quietly=TRUE)) stop("Install ggplot2 for this plot.")
}
common_legend <- function(gplot) {
    .gg()
    g <- ggplot2::ggplotGrob(gplot)$grobs
    boxes <- Filter(function(z) identical(z$name,"guide-box"),g)
    if(length(boxes)) boxes[[1]] else NULL
}
com_legend <- function(gg_plot) common_legend(gg_plot)

theme_Publication <- function(base_size=14, base_family="sans", title_size=1,
                              axis_size=1, lab_size=0.8, leg_size=0.8, strip_size=0.8,
                              y_lab=NULL, x_lab=NULL, tag_size=0.7, top_mar=5, bot_mar=5, ...) {
    .gg()
    txt <- ggplot2::element_text
    rel <- ggplot2::rel
    theme <- ggplot2::theme_classic(base_size=base_size,base_family=base_family) +
        ggplot2::theme(plot.title=txt(face="bold",size=rel(title_size),hjust=0.5),
            plot.tag=txt(face="bold",size=rel(tag_size)),axis.title=txt(size=rel(axis_size)),
            axis.title.y=y_lab,axis.title.x=x_lab,axis.text=txt(size=rel(lab_size)),
            panel.grid.major=ggplot2::element_line(colour="#f0f0f0"),
            legend.position="bottom",legend.text=txt(size=rel(leg_size)),
            legend.title=txt(face="italic",size=rel(leg_size)),
            plot.margin=ggplot2::margin(top_mar,3,bot_mar,3,unit="mm"),
            strip.text=txt(face="bold",size=rel(strip_size)))
    theme + ggplot2::theme(...)
}

scale_fill_Publication <- function(...) {
    .gg()
    ggplot2::scale_fill_manual(values=c("#1F78B4", "#33A02C", "#E31A1C", "#6A3D9A", 
        "#FF00FF", "#8B4513", "#556B2F", "yellow3", "#FF9F00", "paleturquoise4"), ...)
}

scale_fill_Publication2 <- function(...) {
    .gg()
    ggplot2::scale_fill_manual(values=c("red", "blue", "green", "purple", "orange", 
        "skyblue", "yellow", "pink", "brown", "cyan", "darkolivegreen", "darkviolet", "chartreuse", "violet", 
        "maroon"), ...)
}

scale_colour_Publication <- function(...) {
    .gg()
    ggplot2::scale_colour_manual(values=c("#fdb462", "#386cb0", "#ef3b2c", "#7fc97f", 
        "#662506", "#a6cee3", "#fb9a99", "#984ea3", "#ffff33"), ...)
}

scale_colour_Publication2 <- function(...) {
    .gg()
    ggplot2::scale_colour_manual(values=c("#7fc97f", "#662506", "#a6cee3", "#fb9a99", 
        "#ffff33", "#984ea3", "#ef3b2c", "#386cb0", "#fdb462"), ...)
}

scale_colour_Publication3 <- function(...) {
    .gg()
    ggplot2::scale_colour_manual(values=c("#1F78B4", "#33A02C", "#E31A1C", "#6A3D9A", 
        "#FF00FF", "#8B4513", "#556B2F", "yellow3", "#FF9F00", "paleturquoise4"), ...)
}

.rscu_frame <- function(d) {
    if(is.matrix(d)) {
        if(is.null(colnames(d)) || !nrow(d)) stop("Expected samples by named codons.")
        ids <- rownames(d)
        if(is.null(ids)) ids <- paste0("sample",seq_len(nrow(d)))
        d <- data.frame(species=rep(ids,ncol(d)),codon=rep(colnames(d),each=nrow(d)),rscu=c(d))
    }
    if(!is.data.frame(d) || !is.numeric(d$rscu)) stop("Supply a numeric rscu column or matrix.")
    if(is.null(d$amino_acid)) d$amino_acid <- d$AA
    if(is.null(d$amino_acid) && !is.null(d$codon))
        d$amino_acid <- unname(geneticCode()[as.character(d$codon)])
    if(is.null(d$species_aa) && !is.null(d$amino_acid))
        d$species_aa <- if(is.null(d$species)) d$amino_acid else paste(d$amino_acid,d$species,sep="/")
    if(is.null(d$anno_col) && !is.null(d$codon) && !is.null(d$amino_acid))
        d$anno_col <- stats::ave(as.character(d$codon),d$amino_acid,
            FUN=function(z) as.character(match(z,sort(unique(z)))))
    if(!all(c("species_aa","anno_col") %in% names(d))) stop("Missing amino acid, codon or grouping information.")
    d <- d[is.finite(d$rscu),,drop=FALSE]
    if(!nrow(d) || anyNA(d$anno_col) || anyNA(d$species_aa) || any(d$rscu<0))
        stop("Check RSCU values and grouping labels.")
    d$anno_col <- as.factor(d$anno_col)
    if(!is.factor(d$species_aa)) d$species_aa <- factor(d$species_aa,levels=unique(d$species_aa))
    d
}

rscu_plot3 <- function(rscu_pdata) {
    .gg()
    d <- .rscu_frame(rscu_pdata)
    species_aa <- rscu <- anno_col <- NULL
    ggplot2::ggplot(d,ggplot2::aes(x=species_aa,y=rscu,fill=anno_col)) +
        ggplot2::geom_col() + scale_fill_Publication() + theme_Publication() +
        ggplot2::labs(x=NULL,y="RSCU",fill="Codon rank") +
        ggplot2::theme(axis.text.x=ggplot2::element_text(angle=90,hjust=1))
}
rscu_plot2 <- function(rscu_pdata) {
    if(!requireNamespace("patchwork",quietly=TRUE)) stop("Install patchwork for the composite plot.")
    d <- .rscu_frame(rscu_pdata)
    if(is.null(d$codon)) stop("The annotated plot requires a codon column.")
    species_aa <- anno_col <- codon <- NULL
    bars <- rscu_plot3(d) + ggplot2::theme(axis.text.x=ggplot2::element_blank(),legend.position="none")
    key <- ggplot2::ggplot(unique(d[c("species_aa","anno_col","codon")]),
             ggplot2::aes(x=species_aa,y=anno_col,fill=anno_col)) +
        ggplot2::geom_tile(colour="white") + ggplot2::geom_text(ggplot2::aes(label=codon),colour="white",size=3) +
        scale_fill_Publication() + ggplot2::theme_minimal() +
        ggplot2::labs(x=NULL,y=NULL) + ggplot2::theme(legend.position="none",
            axis.text.x=ggplot2::element_text(angle=90,hjust=1))
    patchwork::wrap_plots(bars,key,ncol=1,heights=c(2,1))
}
