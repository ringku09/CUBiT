# Comparative codon usage analysis in four R packages

[35-workflow CSV](comparison.csv) · [Interactive reference links](https://ringku09.github.io/cubit/comparison.html)

## Interpretation for a manuscript

A candidate contribution of cubit is the integration of accession-based CDS retrieval,
annotation comparison, mitochondrial alias matching, auditable gene exclusion,
matched gene panels, statistical comparisons and reports. The same analysis object
retains individual passing genes and identifies samples with complete panels.
This makes the denominator for each comparison explicit.

Use this as a version-specific comparison of documented workflows. It does not
establish priority, biological accuracy, computational superiority or exhaustive
feature parity. A package may support additional work through general R operations.
The rows were selected for this study and must not be summed into a ranking.

## Reading the matrix

- **Native** means implemented in cubit. Some graphics have optional plotting dependencies.
- **Via** identifies an external statistical engine called by cubit. Credit that engine in publications.
- **Partial** indicates a restricted workflow. The cubar pairing integration uses
  standard nuclear decoding only. Mitochondrial tAI needs independently justified weights.
- **NR** means no dedicated workflow was identified in the reviewed sources.
- **Outside scope** marks sequence engineering. cubit analyzes existing sequences.
  It does not implement sequence optimization, model-based redesign or splice-site prevention.

## Evidence and reproducibility

The functions listed for the three comparison packages identify evidence in their
public interfaces. Matching labels do not imply identical defaults. For publication,
identify the translation table, unit of analysis, reference set, missing-family
policy, stop treatment, smoothing, seed and package versions.

| Check | Design and outcome |
|---|---|
| cubar 1.2.0 | Twenty seeded sequences with 500 sense codons each. Counts, GC4d, Sun-style ENC, Fop, tAI, CSC and CSCg agreed under matched definitions using R all.equal with tolerance 1e-10. Tests use supplied yeast tRNA counts and synthetic scores. |
| coRdon 1.26.0 and 1.32.0 | Eleven optional indices checked for output dimensions. ENC compared with a direct call using identical arguments. This validates the adapter, not an independent estimator. KO labels, threshold enrichment, the MA plot and alternative-start option were exercised. |
| RSCUcaller 1.0 | The two calculation functions were loaded from the source checkout using seqinr 4.2-36. Forty simulated coding sequences across tables 1 and 2, one terminal TAA, unit pseudocount, 64 codons each. All 2,560 RSCU values agreed within 1e-10 absolute error. The full graphical package was not installed. |
| Genetic codes | The assignments for all 20 table IDs available in Biostrings 2.74.1 were checked. This covers static codon assignments. It does not validate recoding or organelle-specific tRNA models. |
| Archived agamid study | 431 of 442 gene records passed, 29 of 34 panels were complete, seven annotation changes were recovered and 16,560 circular windows matched the archived GC and skew data. |

The RSCUcaller cross-check uses a trusted checkout. The script redirects the internal
namespace lookup to the local table function, leaving the numerical formula unchanged.
The optional integration tests are conditional, so first install cubar, coRdon,
Biostrings, seqinr and ggplot2 to reproduce the comparisons.

```sh
R CMD INSTALL .
Rscript tests/extended.R
Rscript tests/integrations.R
Rscript pkgdown/check-rscu.R /path/to/RSCUcaller
Rscript inst/examples/validate-agamids.R /path/to/records /path/to/F1_window500_step1.csv
```

The last command needs the archived study inputs. They are not distributed with
the package. Live NCBI records may differ from the archive.

## Sources reviewed

- [cubar 1.2.0 package index](https://mt1022.github.io/cubar/reference/) and [source](https://cran.r-project.org/package=cubar). Liu et al., [Genetics](https://doi.org/10.1093/genetics/iyaf191).
- [coRdon source on Bioconductor release 3.21](https://github.com/bioc/coRdon/tree/dbe946d1cde795ed2414b4090cb5078e4b27cb70), [release 3.24](https://github.com/bioc/coRdon/tree/ca4959ba53e367dc28848d3bfae46ca17879739f) and [Bioconductor reference](https://bioconductor.org/packages/release/bioc/html/coRdon.html).
- [RSCUcaller source](https://github.com/Mordziarz/RSCUcaller/tree/bbb12ffdffb528090fefe26ed58ec8b083f234ca) and Maździarz et al., [BMC Bioinformatics](https://doi.org/10.1186/s12859-025-06166-5).
- [cubit analytical tests](../tests/integrations.R), [additional tests](../tests/extended.R), [RSCU comparison](check-rscu.R) and [study validation](../inst/examples/validate-agamids.R).
