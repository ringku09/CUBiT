\name{cubit}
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
\alias{cubit}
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
\alias{plotCAI}
\alias{plotP2}
\alias{plotENCDensity}
\alias{plotENCRatio}
\alias{plotRSCUHeatmap}
\alias{plotRDAHeatmap}
\alias{plotRDA}
\alias{plotScree}
\alias{plotPhylogeny}
\alias{plotTreeAlignment}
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
\alias{extract_codon_region}
\alias{com_legend}
\alias{getResult}
\alias{fill_emtdf}
\alias{reshape_codon}
\alias{common_legend}
\alias{theme_Publication}
\alias{scale_fill_Publication}
\alias{scale_fill_Publication2}
\alias{scale_colour_Publication}
\alias{scale_colour_Publication2}
\alias{scale_colour_Publication3}
\alias{gene_heatmap}
\alias{tgx_heatmap}
\alias{generate_random_dna}
\alias{compute_pairwise_distances}
\alias{compute_geom_features}
\alias{compute_angles_only}
\alias{compute_triangle_areas_only}
\alias{get_tree}
\alias{rscu_plot2}
\alias{rscu_plot3}
\alias{sim_dna}
\alias{geneDictionary}
\alias{normalizeGene}
\alias{matchGene}
\alias{selectReference}
\alias{inferGene}
\alias{validateGene}
\alias{extractGenes}
\alias{concatenateGenes}
\alias{geneCoverage}
\alias{plotGeneCoverage}
\alias{calculateCAI}
\alias{codonPreference}
\alias{compareAnnotations}
\alias{compareCUB}
\alias{cubitReport}
\alias{detectGeneticCode}
\alias{expectedENC}
\alias{exportCUB}
\alias{p2Components}
\alias{prepareCDS}
\alias{readGenBank}
\alias{sensitivityAnalysis}
\alias{sequenceQC}
\alias{strandAnalysis}
\title{Codon usage analysis and comparative genome maps}
\description{Analyze already oriented coding sequences, compare sample summaries and draw static annotated maps.}
\usage{
extract_codon_region(dna_sequence, code = 1L) 
com_legend(gg_plot) 
getResult(benchmark, species) 
fill_emtdf(df, reference_df) 
reshape_codon(df, name) 
common_legend(gplot) 
theme_Publication(base_size = 14, base_family = "sans", title_size = 1, axis_size = 1, lab_size = 0.8, leg_size = 0.8, 
    strip_size = 0.8, y_lab = NULL, x_lab = NULL, tag_size = 0.7, top_mar = 5, bot_mar = 5, ...) 
scale_fill_Publication(...) 
scale_fill_Publication2(...) 
scale_colour_Publication(...) 
scale_colour_Publication2(...) 
scale_colour_Publication3(...) 
gene_heatmap(..., expr_data, attr_data, probe_id, organism = NULL, com_annotate = TRUE, multicore = FALSE, 
    store = FALSE, x_angle = 45, legend_pos = "right", tag = NULL, tag_size = 1, output_dir = NULL, 
    error_call = NULL) 
tgx_heatmap(group_list, ge_matrix, metadata, probes, dose = "High", time = "24 hr", names_format = "compound-dose-time", 
    annotation_compound = FALSE, annotation_legend = TRUE, ...) 
generate_random_dna(min_len = 40, max_len = 50) 
compute_pairwise_distances(df) 
compute_geom_features(df) 
compute_angles_only(df) 
compute_triangle_areas_only(df) 
get_tree(phylo_seqs, align_method = "ClustalW", dist_model = "K80", circular = TRUE, plot = TRUE) 
rscu_plot2(rscu_pdata, average = FALSE, code = NULL) 
rscu_plot3(rscu_pdata, average = FALSE, code = NULL, annotate = FALSE) 
sim_dna(length) 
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
CUBiT(...)
cubit(x = NULL, file = NULL, accession = NULL, code = 1L, invalid = c("error", "exclude"),
    genes = NULL, analysis = "both", genome_type = if (code == 2) "mitochondrial" else "other",
    gene_matching = "auto", allow_partial = FALSE, omit_first = FALSE, infer_missing = FALSE,
    reference = "auto", genomes = NULL, min_identity = 0.75, approved = NULL, quality_control = TRUE,
    statistical_tests = FALSE, sensitivity = FALSE, B = 1999L)
geneDictionary(genome_type = "mitochondrial") 
normalizeGene(genes, genome_type = "mitochondrial") 
matchGene(symbol, product = NA_character_, synonym = NA_character_, genome_type = "mitochondrial", 
    gene_matching = "auto") 
selectReference(references, reference = "auto") 
inferGene(genome, references, reference = "auto", min_identity = 0.75, circular = TRUE) 
validateGene(sequence, header = "", code = 2L, allow_partial = FALSE, omit_first = FALSE) 
extractGenes(genes, accession = NULL, x = NULL, file = NULL, code = 2L, genome_type = if (code == 
    2) "mitochondrial" else "other", gene_matching = "auto", allow_partial = FALSE, omit_first = FALSE, 
    infer_missing = FALSE, reference = "auto", genomes = NULL, min_identity = 0.75, approved = NULL) 
concatenateGenes(genes, code = 2L) 
geneCoverage(x) 
plotGeneCoverage(x) 
demoGenome(layout = "circular", file = NULL) 
df2matrix(x) 
dinucl_oddratio(x) 
enc_ratio(seqs, code = NULL, method = "auto", B = 1999L, background = NULL)
encratio_tab(seqs, code = NULL, method = "auto", B = 1999L, background = NULL)
exampleGenome() 
extract_codons(sequence) 
fetchNCBI(accession, format = c("fasta_cds_na", "gb", "fasta"), metadata = FALSE)
filter_codon(sequence) 
gene_codon(genbank_id) 
gene_seq(genbank_id) 
geneticCode(code = 1L) 
get_cai.enc(species_seq, exp_genes, code = 1L, pseudocount = 0)
get_com3(seq_list) 
get_component(seqs) 
get_ENC(gene_seqs, code = 1L, method = "wright")
get_encGC3(seqs, code = 1L) 
get_GC3s(gene_seqs, code = 1L) 
get_neutral(seqs) 
get_p2(sequence, details = FALSE)
get_pr2(seq_list) 
get_rda(x, predictors) 
get_rscu(seqs, code = 1L) 
get_seq(genbank_ids, all_pcgs = NULL) 
get_taxinfo(genbank_ids) 
gn2spec_seq(gene_seq) 
hamming_distance(x, y) 
ilrTransform(x, pseudocount = 0.5) 
indexStability(x, B = 500L) 
nucl_freq(x) 
plot_heatmap(x, group = NULL, cluster = FALSE)
plotCAI(x, group = NULL)
plotP2(x, group = NULL)
plotENCDensity(x, group = NULL)
plotENCRatio(x, group = NULL, breaks = c(-Inf, -0.1, 0.1, 0.3, Inf))
plotRSCUHeatmap(x, group = NULL, code = NULL, cluster = FALSE, ...)
plotRDAHeatmap(x, group = NULL, cluster = FALSE, ...)
plotRDA(x, predictors, group = NULL)
plotScree(x)
plotPhylogeny(tree, group = NULL, layout = "fan", ...)
plotTreeAlignment(tree, alignment, sites = NULL) 
plotCOA(x) 
plotComposition(x) 
plotConcordance(x) 
plotENC(x, group = NULL, code = NULL) 
plotGenome(x = NULL, genome_length = NULL, title = "Genome", sequence = NULL, window = 200,
    metric = NULL, colors = c(CDS = "#11698A", tRNA = "#DE9327", rRNA = "#209A85", control = "#9861AB",
        gene = "#11698A"), layout = "auto", topology = NULL, tracks = NULL, labels = TRUE,
    legend = TRUE, features = NULL, file = NULL, step = NULL)
plotHeatmap(x) 
plotNetwork(x, threshold = 0.7) 
plotNeutrality(x, group = NULL) 
plotPCA(x) 
plotPR2(x, group = NULL, centroid = !is.null(group)) 
plotRSCU(x) 
plotStability(x) 
pr2_seqs(seqs) 
readFASTA(file) 
reversecomplement(codon) 
rscu_plot(x = NULL, average = NULL, code = NULL, rscu_pdata = NULL) 
rscu2p2(df) 
rusc_seq(seq, code = 1L) 
seq_pos3(sequence, pos = 3, frame = 0) 
species_seq(genbank_ids) 
unique_seq(seqs) 
unique_species(species_vector) 
validateCDS(x, code = 1L) 
calculateCAI(x, reference = "pooled", code = 1L, pseudocount = 0)
codonPreference(x, group = NULL, code = NULL, threshold = 1.6)
compareAnnotations(x, y)
compareCUB(x, group, metrics = c("GC3", "GC3s", "ENC", "P2"), method = "auto", block = NULL,
    B = 1999L, adjust = "BH")
cubitReport(x, file = "cubit.html", overwrite = FALSE)
detectGeneticCode(x)
expectedENC(x, code = NULL, method = "auto", B = 1999L, background = NULL)
exportCUB(x, directory = "cubit-results", overwrite = FALSE)
p2Components(sequence)
prepareCDS(x, code = 1L, allow_partial = FALSE, incomplete = "strict", ambiguous = "exclude")
readGenBank(file = NULL, records = NULL)
sensitivityAnalysis(x, code = NULL)
sequenceQC(x, code = 1L)
strandAnalysis(x, strand = NULL, metrics = c("GC3", "GC3s", "ENC", "P2"))
}
\arguments{
\item{quality_control}{Include additional quality fields for ordinary CDS input. Mandatory validation and panel checks always run.}
\item{statistical_tests}{Run global, fourfold PR2 and conditional ENC tests.}
\item{sensitivity}{Compare two ENC estimators.}
\item{records}{List of GenBank records, each a vector of lines.}
\item{incomplete}{Use strict validation or trim trailing bases explicitly.}
\item{ambiguous}{Exclude ambiguous sequences or use omit_codon to remove affected triplets.}
\item{strand}{A plus or minus sign per row, inferred from gene metadata if available.}
\item{metrics}{Summary columns for comparison.}
\item{step}{Optional positive start increment up to window size for complete sliding windows.}
\item{details}{Return codon counts with the P2 statistic.}
\item{directory}{Destination directory for CSV tables.}
\item{overwrite}{Permit replacement of existing output.}
\item{background}{Optional named weights for sense codons.}
\item{block}{Optional blocking labels for paired comparisons.}
\item{adjust}{Multiple testing correction for comparisons.}
\item{genes}{Character vector of requested gene names in concatenation order. For concatenateGenes, a named list of gene vectors indexed by sample.}
\item{analysis}{One of both, separate or concatenated. Only used when genes are selected.}
\item{genome_type}{Use mitochondrial for the curated 13-gene dictionary or other for case normalization only. The default follows the genetic code.}
\item{gene_matching}{Use auto for aliases and product names or exact for case-sensitive symbols.}
\item{allow_partial}{Allow records explicitly marked partial if they pass frame and sequence checks.}
\item{omit_first}{Drop the initial triplet of each selected coding sequence.}
\item{infer_missing}{Search missing genes in the vertebrate mitochondrial target genome. Off by default.}
\item{reference}{Use auto for the other samples, a vector of donor IDs or a separate named list of annotated reference CDS vectors. For lower-level helpers, auto or a subset of donor IDs. For CAI use pooled or explicit reference sequences.}
\item{genomes}{Named DNA character vector of complete vertebrate mitochondrial genomes, indexed by target ID.}
\item{min_identity}{Minimum nucleotide identity fraction over the ungapped comparison.}
\item{approved}{Explicitly reviewed candidates, identified as accession:canonical_gene. Only review status is eligible.}
\item{symbol}{Gene symbols as supplied in annotations.}
\item{product}{Full product descriptions. Recognized mitochondrial descriptions provide supporting matches.}
\item{synonym}{Gene aliases separated by commas, semicolons or vertical bars.}
\item{references}{Uniquely named vector of stop-free reference coding bodies for one gene, in uppercase coding orientation.}
\item{genome}{One target mitochondrial DNA string of 60 to 100000 bases.}
\item{header}{Original annotated CDS FASTA header.}
\item{all_pcgs}{NULL returns CDS by accession. TRUE keeps records with exactly 13 CDS and groups by gene. FALSE groups all records by gene. Missing genes yield NA.}
\item{dna_sequence}{One forward DNA string. Only ATG starts are searched.}
\item{benchmark}{Unique gene labels in circular order.}
\item{species}{List of gene orders, optionally named. Alternating headers and orders are also accepted.}
\item{reference_df}{Reference data frame with a Gene column in matching row order.}
\item{name}{Species label for the output row.}
\item{length}{Number of independent uniform DNA bases to sample.}
\item{min_len}{Minimum length inclusive.}
\item{max_len}{Maximum length inclusive.}
\item{phylo_seqs}{Named DNA character vector with three or more samples.}
\item{align_method}{ClustalW, ClustalOmega or Muscle (v5) on PATH, or none for an existing alignment.}
\item{dist_model}{DNA distance model passed to ape.}
\item{circular}{Allow origin-spanning gene hits in inferGene. In get_tree, draw a fan if TRUE.}
\item{plot}{Whether to draw the tree.}
\item{gg_plot}{A ggplot object.}
\item{gplot}{A ggplot object.}
\item{base_size}{Text size in points.}
\item{base_family}{Font family.}
\item{title_size}{Relative title size.}
\item{axis_size}{Relative axis title size.}
\item{lab_size}{Relative tick label size.}
\item{leg_size}{Relative legend text size.}
\item{strip_size}{Relative facet label size.}
\item{y_lab}{Optional ggplot2 y title element.}
\item{x_lab}{Optional ggplot2 x title element.}
\item{tag_size}{Relative plot tag size.}
\item{top_mar}{Top margin in millimetres.}
\item{bot_mar}{Bottom margin in millimetres.}
\item{...}{For CUBiT, arguments forwarded to cubit. Extra theme, scale, ape tree or pheatmap options. For gene_heatmap pass a named list of compound groups.}
\item{rscu_pdata}{Long table with codon, rscu and AA or amino_acid. Optional species, species_aa and anno_col. Also accepts cubit results or samples by codons matrices. Specify code for mitochondrial matrices.}
\item{expr_data}{Numeric probe-by-sample matrix with row identifiers.}
\item{attr_data}{Data frame with compound (or compound_name), dose, time and optional group. Use sample_id or row names to match sample columns, otherwise supply rows in sample order.}
\item{probe_id}{Probe identifiers to average across rows.}
\item{organism}{Optional title label. No external probe mapping is applied.}
\item{com_annotate}{Display compound labels.}
\item{multicore}{Compatibility argument. Only FALSE is supported.}
\item{store}{Save gene_heatmap.pdf in the output directory.}
\item{x_angle}{Tick label angle in degrees.}
\item{legend_pos}{Right or bottom, in lowercase.}
\item{tag}{Optional plot tag.}
\item{output_dir}{Existing destination directory for a saved PDF.}
\item{error_call}{Reserved for compatibility.}
\item{group_list}{Named list of nonoverlapping compound vectors.}
\item{ge_matrix}{Probe-by-sample expression matrix.}
\item{metadata}{Sample information as for attr_data. For fetchNCBI request retrieval information and parsed GenBank features.}
\item{probes}{Probe row identifiers.}
\item{dose}{Selected dose labels.}
\item{time}{Selected time labels.}
\item{names_format}{Hyphen-separated selection of compound, dose and time fields.}
\item{annotation_compound}{Add compound annotations.}
\item{annotation_legend}{Display the annotation legend.}
\item{seqs}{Coding sequences or a named list for grouped helpers.}
\item{x}{Sequences, feature table, matrix or result. For selected genes, use a named list of samples containing named CDS vectors. Coverage functions accept the selection result or its gene mapping table.}
\item{pseudocount}{Amount added to all counts before log ratios. For CAI add this to pooled reference counts.}
\item{val}{Value to match.}
\item{arr}{Vector to search.}
\item{sequence}{A DNA sequence. For genome plots also accepts a single-record FASTA path.}
\item{exp_genes}{Explicit names or row indices of the reference subset.}
\item{code}{NCBI table 1, 2 or 11. Initiation exceptions are not reassigned. Use auto with annotated input to cubit.}
\item{genbank_ids}{NCBI nucleotide accessions.}
\item{threshold}{Minimum absolute Spearman correlation for descriptive edges. For codonPreference use an RSCU cutoff.}
\item{tree}{An ape phylo object with unique tip labels.}
\item{alignment}{Named aligned DNA strings, one per tip.}
\item{sites}{Optional one-based alignment column indices.}
\item{average}{Average finite RSCU values per codon, weighting each sample equally. NULL preserves legacy matrix bar plots.}
\item{annotate}{Add a codon key below the stacked bars using patchwork.}
\item{centroid}{Mark the mean of complete PR2 coordinates per group.}
\item{cluster}{Cluster both dimensions of a complete matrix.}
\item{breaks}{Increasing ratio bin boundaries covering every finite value.}
\item{group}{Labels in row order, two levels for compareGroups. For trees use tip order or names matching the tips.}
\item{genodata}{Diploid dosage vector or matrix with variants in columns.}
\item{cds}{In-frame coding sequences.}
\item{method}{Correlation method. For ENC select wright or sun. For expected ENC select auto, wright or simulate. For comparisons see cubGroupTest.}
\item{file}{Input FASTA path for reading, or PDF, PNG or SVG path for plotting. Also GenBank input paths or an HTML report destination.}
\item{accession}{NCBI nucleotide accession(s). The main analysis requests annotated CDS FASTA.}
\item{invalid}{Stop on invalid sequences or exclude them and retain the QC record.}
\item{layout}{For genomes use auto, circular, linear, comparative, ideogram or genomewide. For trees use fan, phylogram, cladogram, unrooted or radial.}
\item{format}{NCBI return format for annotated CDS, record metadata or reference FASTA.}
\item{genbank_id}{One NCBI nucleotide accession.}
\item{species_seq}{Coding sequence vector with reference sequences included.}
\item{seq_list}{Named sequences.}
\item{gene_seqs}{Vector of oriented coding DNA strings.}
\item{predictors}{Numeric predictor matrix in matching row order.}
\item{gene_seq}{Named list of genes with matched sample identifiers.}
\item{y}{Second equal-length vector.}
\item{B}{Number of independent-row bootstrap replicates. Also the number of simulation replicates.}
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
\item{df}{Codon table, Gene/Start/End data frame, or 3D landmarks with columns X1, Y1, Z1, X2, Y2, Z2 and so on.}
\item{seq}{One coding sequence.}
\item{pos}{Position 1 to 3.}
\item{frame}{Offset of 0, 1 or 2.}
\item{species_vector}{Vector of taxon names.}
}
\details{
For a vertebrate mitochondrial panel use genes = "all" and code = 2.
With this panel or code = "auto", accession input uses GenBank. readGenBank accepts
one nucleotide record per file with simple contiguous or complemented CDS locations.
Automatic detection requires one consistent annotated translation table.
compareAnnotations checks CDS coordinates on identical DNA.
The gene_summary includes individual passing genes. Separate and concatenated
results require complete panels. Optional tests and estimator comparisons use
the concatenated panel in both mode and each complete-panel gene in separate mode.
prepareCDS returns retained sequences and a quality log. Removing codons can
change adjacency, so use explicit omission for codon counts only.

get_ENC defaults to wright. The sun option uses subfamilies sharing the first
two bases, unit pseudocounts, frequency weighting and full diversity for absent
classes. sensitivityAnalysis returns both estimates and their difference.
expectedENC returns observed and expected ENC, GC3s and the relative shortfall.
Auto uses the Wright curve for codes 1 and 11 and conditional simulation for
code 2 or custom weights. Simulation preserves amino acid counts, drawing
synonyms uniformly unless weights are supplied. Set the random seed for replication.
calculateCAI accepts pooled or external coding sequences as reference.
P2 is (WWC + SST) divided by (WWY + SSY). codonPreference counts strict
threshold exceedances across samples. strandAnalysis is descriptive.
compareCUB forwards selected columns to cubGroupTest. exportCUB and cubitReport
return output paths invisibly. Reports summarize tests without inferring causes.

With genes supplied, cubit first runs extractGenes and analyzes the same complete
sample panel in all requested modes. Ambiguous, absent and invalid annotations
are recorded in the quality table. Samples failing any requested gene are
excluded regardless of invalid. See the getting-started vignette for the input
format and review procedure. Annotations retain source coordinates. Inferred
coordinates represent the proposed sense-codon interval (before omit_first)
on the forward reference, one-based inclusive, with start greater than end
for a circular wrap. The strand field gives orientation.

Recovery searches both strands with exact nine-base seeds and tests ungapped
coding windows supported by the supplied reference lengths. It requires at least
two seed votes and 80 percent translated identity after the first residue.
Near ties at different locations, uncertain boundaries and discordant known
neighbours cannot be approved. A candidate requires independent review even
when identity is high. This heuristic can miss divergent or gapped genes.

For get_seq, explicit logical all_pcgs requires unique gene tags in the FASTA headers. Accessions identify samples. Exactly 13 records is a count filter and does not establish gene identity or completeness.

getResult compares both directed neighbours around a circular genome. Missing genes score two, repeated occurrences contribute separately. This is a descriptive mismatch score. It is not an estimate of the number of rearrangements. In alternating header inputs, an initial integer outside the benchmark is treated as a count.

Landmark angles use degrees at the middle index. Coincident arms give NA. Distances and areas use coordinate units and squared units. With ten or more points, underscores disambiguate indices.

Expression heatmaps use supplied values without computing fold changes or inferring gene symbols. gene_heatmap averages selected probes and replicate samples. tgx_heatmap averages replicates by condition and defaults to row scaling only when all rows vary. Pass scale = "none" to preserve the original units.

Use cubit with a named character vector, a CDS FASTA file, or nucleotide accessions. Use one code per call. Terminal stops are excluded from summary measurements. Internal stops, ambiguity and incomplete triplets fail validation. Basic checks do not establish reading frame or completeness.

Counts and RSCU are sample-by-codon matrices. Unobserved families have undefined RSCU. ENC uses average unbiased homozygosity by degeneracy class with a lower bound of one over class size. Missing classes yield NA. The analytical expected ENC curve assumes the standard sense families. By default CAI uses unsmoothed within-family relative weights and omits singletons. Missing reference families yield NA, while an unobserved codon in a represented family gives zero. SCUO is one minus count-weighted normalized family entropy. PR2 here covers all third positions.

Use nonnegative raw counts with codonPCA, codonCOA and the log-ratio functions. Use numeric summary columns for concordance, stability and compareGroups. The two-group rank test uses BH correction. Bootstrap intervals are percentile intervals for independent rows. Network edges are exploratory. get_rda performs centered multivariate regression followed by PCA on fitted values.

plotGenome accepts start and end (one-based inclusive), type, strand (+, - or *), label and optional genome, seqid and metric columns. Circular start greater than end wraps across the origin. Provide one row per segment. Overlaps may overplot. Metrics are supplied by the user. By default GC and skew use non-overlapping windows with ambiguous bases excluded. A reference FASTA alone does not provide gene annotation.

plotRSCU displays mean codon values. rscu_plot3 returns a ggplot of stacked
synonymous values, or a patchwork with a codon key. rscu_plot2 requests this
key. For comparisons use average = FALSE. In long data use species or sample
labels to distinguish replicates. Missing families are omitted, zeros retained.

plot_heatmap takes a numeric matrix with optional row groups. It uses pheatmap
for annotations, clustering or constant and single-dimension inputs.
plotRSCUHeatmap labels codons by amino acid. plotRDAHeatmap accepts supplied
numeric scores or loadings. plotRDA uses get_rda on the supplied response,
with predictors in matching order. Arrow coordinates are correlations with
constrained axes, scaled together for display. Percentages refer to fitted
variation. For comparison with cubRdaTest first transform counts with clrTransform.
plotScree accepts a prcomp fit or counts for codonPCA.

plotCAI takes ENC and CAI columns. plotP2 accepts a numeric vector or P2
column. plotENCRatio and plotENCDensity accept a numeric vector or ratio
column, or encTest output for (expected - ENC) / expected. Density shading spans the interquartile range. The default bins
include the lower endpoint. Nonfinite ratios are omitted. For mitochondrial
data supply the cubit result or specify code = 2 to plotENC to suppress
the standard-code reference curve. plotNeutrality returns a fitted model
or a list for groups with varying GC3. plotPR2 returns group centers.
plotTreeAlignment uses topology only, maps strings by tip label and returns
the displayed matrix in bottom-to-top order. Gray tiles mark ambiguity and gaps.

plotENC, plotNeutrality, plotPR2 and plotComposition use the summary table. plotStability uses the bootstrap table. plotNetwork and plotConcordance take numeric index columns. Grouped helpers apply corresponding analyses separately to each list element. See MIGRATION.txt for the upstream inventory.
}
\value{geneDictionary and matchGene return tables. normalizeGene returns symbols.
selectReference returns eligible donor bodies. inferGene returns a candidate
table or NULL. validateGene returns status and a cleaned sequence. extractGenes
returns genes, retained sample names, quality, coverage, mapping, coordinates
and inferred candidates. With genes specified, cubit adds separate and/or
concatenated results when samples qualify. concatenateGenes returns named
strings. geneCoverage and plotGeneCoverage return a status matrix, invisibly
for the plot. extract_codon_region returns a DNA string including its stop or NULL. Simulators return character strings. getResult returns result (per-gene scores), count, rs (totals by sample) and cnt. Landmark and codon table helpers return data frames. get_tree invisibly returns an ape phylo object. Publication helpers return theme, scale, legend (or NULL), ggplot, patchwork or pheatmap objects. Without gene selection, cubit returns summary, quality, counts, rscu, dinucleotide and code. Import helpers return named sequences, lists or metadata. Index and composition functions return numeric vectors, matrices or tables. Ordinations return fit objects or scores. Graphics draw to the active device or a file. plotGenome invisibly returns layout, lengths, tracks and bins.}
\examples{
normalizeGene(c("COI","MT-CYB","nad1"))
samples <- list(A=c(COI="ATGGCTTAA",cytb="ATGCCCTAG"),
                B=c(COX1="ATGGCCTAA",COB="ATGCCTTAG"))
panel <- cubit(samples, genes=c("COX1","CYTB"), code=2)
panel$gene_coverage
panel$concatenated$summary

extract_codon_region("CATGCTAACCTAA")
getResult(c("A","B","C"), list(x=c("B","C","A")))
compute_geom_features(data.frame(X1=0,Y1=0,Z1=0,X2=3,Y2=0,Z2=0,X3=0,Y3=4,Z3=0))

x <- c(first='GCTGCCGCA', second='GCGGCTGCC')
a <- cubit(x)
a$summary
validateCDS(x)
demoGenome('linear')
}
