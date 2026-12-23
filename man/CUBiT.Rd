\name{CUBiT}
\alias{add_seqs}
\alias{aitchison}
\alias{arr_count}
\alias{arr_counts}
\alias{atgc_npos3}
\alias{cai_seqs}
\alias{cds_codon}
\alias{clrTransform}
\alias{codon_seq}
\alias{codonCOA}
\alias{codonCounts}
\alias{codonEntropy}
\alias{codonNetwork}
\alias{codonPCA}
\alias{com3_seqs}
\alias{compareGroups}
\alias{composition}
\alias{compute_MAF}
\alias{ComputeNEC}
\alias{concordance}
\alias{CUBiT}
\alias{demoGenome}
\alias{df2matrix}
\alias{dinucl_oddratio}
\alias{enc_ratio}
\alias{encratio_tab}
\alias{exampleGenome}
\alias{extract_codons}
\alias{fetchNCBI}
\alias{filter_codon}
\alias{gene_codon}
\alias{gene_seq}
\alias{geneticCode}
\alias{get_cai.enc}
\alias{get_com3}
\alias{get_component}
\alias{get_ENC}
\alias{get_encGC3}
\alias{get_GC3s}
\alias{get_neutral}
\alias{get_p2}
\alias{get_pr2}
\alias{get_rda}
\alias{get_rscu}
\alias{get_seq}
\alias{get_taxinfo}
\alias{gn2spec_seq}
\alias{hamming_distance}
\alias{ilrTransform}
\alias{indexStability}
\alias{nucl_freq}
\alias{plot_heatmap}
\alias{plotCOA}
\alias{plotComposition}
\alias{plotConcordance}
\alias{plotENC}
\alias{plotGenome}
\alias{plotHeatmap}
\alias{plotNetwork}
\alias{plotNeutrality}
\alias{plotPCA}
\alias{plotPR2}
\alias{plotRSCU}
\alias{plotStability}
\alias{pr2_seqs}
\alias{readFASTA}
\alias{reversecomplement}
\alias{rscu_plot}
\alias{rscu2p2}
\alias{rusc_seq}
\alias{seq_pos3}
\alias{species_seq}
\alias{unique_seq}
\alias{unique_species}
\alias{validateCDS}
\title{Codon usage analysis and comparative genome maps}
\description{Analyze already oriented coding sequences, compare sample summaries and draw static annotated maps.}
\usage{
add_seqs(seqs) 
aitchison(x, pseudocount = 0.5) 
arr_count(val, arr) 
arr_counts(val, arr) 
atgc_npos3(sequence) 
cai_seqs(seqs, exp_genes, code = 1L) 
cds_codon(genbank_ids) 
clrTransform(x, pseudocount = 0.5) 
codon_seq(seqs) 
codonCOA(x) 
codonCounts(x, code = 1L) 
codonEntropy(x, code = 1L) 
codonNetwork(x, threshold = 0.7) 
codonPCA(x, pseudocount = 0.5) 
com3_seqs(seqs) 
compareGroups(x, group) 
composition(x) 
compute_MAF(genodata) 
ComputeNEC(cds, code = 1L) 
concordance(x, method = c("spearman", "kendall", "pearson")) 
CUBiT(x = NULL, file = NULL, accession = NULL, code = 1L, invalid = c("error", 
    "exclude")) 
demoGenome(layout = "circular", file = NULL) 
df2matrix(x) 
dinucl_oddratio(x) 
enc_ratio(seqs) 
encratio_tab(seqs) 
exampleGenome() 
extract_codons(sequence) 
fetchNCBI(accession, format = c("fasta_cds_na", "gb", "fasta")) 
filter_codon(sequence) 
gene_codon(genbank_id) 
gene_seq(genbank_id) 
geneticCode(code = 1L) 
get_cai.enc(species_seq, exp_genes, code = 1L) 
get_com3(seq_list) 
get_component(seqs) 
get_ENC(gene_seqs, code = 1L) 
get_encGC3(seqs, code = 1L) 
get_GC3s(gene_seqs, code = 1L) 
get_neutral(seqs) 
get_p2(sequence) 
get_pr2(seq_list) 
get_rda(x, predictors) 
get_rscu(seqs, code = 1L) 
get_seq(genbank_ids) 
get_taxinfo(genbank_ids) 
gn2spec_seq(gene_seq) 
hamming_distance(x, y) 
ilrTransform(x, pseudocount = 0.5) 
indexStability(x, B = 500L) 
nucl_freq(x) 
plot_heatmap(x) 
plotCOA(x) 
plotComposition(x) 
plotConcordance(x) 
plotENC(x) 
plotGenome(x = NULL, genome_length = NULL, title = "Genome", sequence = NULL, 
    window = 200, metric = NULL, colors = c(CDS = "#11698A", tRNA = "#DE9327", 
        rRNA = "#209A85", control = "#9861AB", gene = "#11698A"), layout = "auto", 
    topology = NULL, tracks = NULL, labels = TRUE, legend = TRUE, features = NULL, 
    file = NULL) 
plotHeatmap(x) 
plotNetwork(x, threshold = 0.7) 
plotNeutrality(x) 
plotPCA(x) 
plotPR2(x) 
plotRSCU(x) 
plotStability(x) 
pr2_seqs(seqs) 
readFASTA(file) 
reversecomplement(codon) 
rscu_plot(x) 
rscu2p2(df) 
rusc_seq(seq, code = 1L) 
seq_pos3(sequence, pos = 3, frame = 0) 
species_seq(genbank_ids) 
unique_seq(seqs) 
unique_species(species_vector) 
validateCDS(x, code = 1L) 
}
\arguments{
\item{seqs}{Coding sequences or a named list for grouped helpers.}
\item{x}{Sequences, a feature table, numeric matrix, or analysis result as described below.}
\item{pseudocount}{Amount added to all counts before log ratios.}
\item{val}{Value to match.}
\item{arr}{Vector to search.}
\item{sequence}{A DNA sequence. For genome plots also accepts a single-record FASTA path.}
\item{exp_genes}{Explicit names or row indices of the reference subset.}
\item{code}{NCBI table 1, 2 or 11. Initiation exceptions are not reassigned.}
\item{genbank_ids}{NCBI nucleotide accessions.}
\item{threshold}{Minimum absolute Spearman correlation for descriptive edges.}
\item{group}{Two-level group labels in row order.}
\item{genodata}{Diploid dosage vector or matrix with variants in columns.}
\item{cds}{In-frame coding sequences.}
\item{method}{Correlation method.}
\item{file}{Input FASTA path for reading, or PDF, PNG or SVG path for plotting.}
\item{accession}{NCBI nucleotide accession(s). The main analysis requests annotated CDS FASTA.}
\item{invalid}{Stop on invalid sequences or exclude them and retain the QC record.}
\item{layout}{auto, circular, linear, comparative, ideogram or genomewide.}
\item{format}{NCBI return format for annotated CDS, record metadata or reference FASTA.}
\item{genbank_id}{One NCBI nucleotide accession.}
\item{species_seq}{Coding sequence vector with reference sequences included.}
\item{seq_list}{Named sequences.}
\item{gene_seqs}{Vector of oriented coding DNA strings.}
\item{predictors}{Numeric predictor matrix in matching row order.}
\item{gene_seq}{Named list of genes with matched sample identifiers.}
\item{y}{Second equal-length vector.}
\item{B}{Number of independent-row bootstrap replicates.}
\item{genome_length}{Full length or lengths named by genome or seqid.}
\item{title}{Short display title.}
\item{window}{Window width in bases.}
\item{metric}{Nonnegative numeric annotation column.}
\item{colors}{Named feature colors.}
\item{topology}{Declared circular or linear topology. Unknown defaults to linear for single references.}
\item{tracks}{Vector of genes, GC, GCskew and numeric feature names. Sequence tracks require a reference.}
\item{labels}{Display gene labels where space permits.}
\item{legend}{Show a color key.}
\item{features}{Alternative name for the feature table.}
\item{codon}{DNA string or strings.}
\item{df}{Codon data frame from rusc_seq.}
\item{seq}{One coding sequence.}
\item{pos}{Position 1 to 3.}
\item{frame}{Offset of 0, 1 or 2.}
\item{species_vector}{Vector of taxon names.}
}
\details{
Use CUBiT with a named character vector, a CDS FASTA file, or nucleotide accessions. Use one code per call. Terminal stops are excluded from summary measurements. Internal stops, ambiguity and incomplete triplets fail validation. Basic checks do not establish reading frame or completeness.

Counts and RSCU are sample-by-codon matrices. Unobserved families have undefined RSCU. ENC uses average unbiased homozygosity by degeneracy class with a lower bound of one over class size. Missing classes yield NA. The expected ENC curve and enc_ratio assume the standard genetic code. CAI uses unsmoothed within-family relative weights and omits singletons. Missing reference families yield NA, while an unobserved codon in a represented family gives zero. SCUO is one minus count-weighted normalized family entropy. PR2 here covers all third positions.

Use nonnegative raw counts with codonPCA, codonCOA and the log-ratio functions. Use numeric summary columns for concordance, stability and compareGroups. The two-group rank test uses BH correction. Bootstrap intervals are percentile intervals for independent rows. Network edges are exploratory. get_rda performs centered multivariate regression followed by PCA on fitted values.

plotGenome accepts start and end (one-based inclusive), type, strand (+, - or *), label and optional genome, seqid and metric columns. Circular start greater than end wraps across the origin. Provide one row per segment. Overlaps may overplot. Metrics are supplied by the user. GC and skew use non-overlapping windows with ambiguous bases excluded. A reference FASTA alone does not provide gene annotation.

plotRSCU expects an RSCU matrix. plotENC, plotNeutrality, plotPR2 and plotComposition use the summary table. plotStability uses the bootstrap table. plotNetwork and plotConcordance take numeric index columns. Grouped helpers apply corresponding analyses separately to each list element. See MIGRATION.txt for the upstream inventory.
}
\value{CUBiT returns summary, quality, counts, rscu, dinucleotide and code. Import helpers return named sequences, lists or metadata. Index and composition functions return numeric vectors, matrices or tables. Ordinations return fit objects or scores. Graphics draw to the active device or a file. plotGenome invisibly returns layout, lengths, tracks and bins.}
\examples{
x <- c(first='GCTGCCGCA', second='GCGGCTGCC')
a <- CUBiT(x)
a$summary
validateCDS(x)
demoGenome('linear')
}
