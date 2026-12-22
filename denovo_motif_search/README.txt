Supplementary Data - De novo promoter motif search per expression cluster
Bdellovibrio bacteriovorus HD100 (NC_005363.1)

OVERVIEW
The promoters of each of the eight expression clusters were searched for
enriched sequence motifs de novo with STREME and MEME (MEME Suite v5.5.9).
Discovered motifs were compared with the PRODORIC database (release 2021.9)
using Tomtom, and every promoter was scanned with each motif to test
target-versus-control enrichment.

Key results
  cluster 1 (attack phase): MEME-2, WGCCGATAAGWWNNNYATGAVAAH, 55 sites,
    E = 2.4e-58; contains the FliA -10 element (CCGATAA) of the B.
    bacteriovorus FliA consensus TTAAG-N16-CCGATA (Karunker et al. 2013).
    PRODORIC contains no FliA/sigma28 matrix, so this assignment rests on
    the published consensus, not on a Tomtom match.
  cluster 5 (peak at T20): MEME-3, GGCACGVMCCTTGCWHTAWKG, 45 sites,
    E = 9.3e-19; matched by Tomtom to the sigma54 (RpoN) promoter element,
    PRODORIC MX000234, q = 0.008.
Full per-motif statistics: results/motif_summary_all_clusters.csv

METHOD
Promoters. Operons were predicted from the RefSeq annotation by joining
adjacent genes on the same strand separated by < 50 bp whose mean expression
profiles correlated at r > 0.8. One promoter window was taken per operon,
upstream of its first transcribed gene: -300 to +50 bp relative to the start
codon, or -150 to +30 bp around a transcription start site mapped by Karunker
et al. (2013) when one lay within 500 bp upstream (132 promoters). Only
operons containing at least one clustered gene were used (2,754 promoters).

Discovery. For each cluster, the promoters of that cluster were the target set
and the promoters of all other clusters the control set.
  STREME: --p target --n control --dna --minw 6 --maxw 24 --nmotifs 8
  MEME:   target only, -mod zoops -nmotifs 4 -minw 6 -maxw 24 -revcomp
          -markov_order 2 (MEME does not use a control set)
  SEA:    known PRODORIC motifs, target vs control
  Tomtom: -no-ssc -min-overlap 5 -dist pearson -evalue -thresh 10,
          against PRODORIC 2021.9

Enrichment scan. Every promoter was scanned on both strands with each
discovered motif (log-odds against promoter base composition; best site per
promoter; score threshold at a 1e-4 per-promoter false-positive rate,
estimated from shuffled promoters). The fraction of target and control
promoters with a site was compared with a one-sided Fisher exact test,
Bonferroni-corrected across motifs, and the median site position relative to
the promoter anchor was recorded.

FILES
code/cluster_motif_pipeline.py   full pipeline (Python 3, pandas, numpy,
                                 scipy; calls the MEME Suite)
input/clusters.csv               gene -> expression cluster (3,548 genes)
input/all_promoters.fasta        the 2,754 promoter windows, named by the
                                 first gene of each operon
input/karunker2013_TableS2.csv   published attack-phase TSSs (Karunker et
                                 al. 2013, PLoS ONE 8:e61850, Table S2;
                                 CC BY 4.0), used to anchor promoter windows
results/motif_summary_all_clusters.csv
                                 one row per discovered motif: sites,
                                 E-value, best PRODORIC match and q-value,
                                 enrichment in target vs control, median
                                 position
results/all_clusters_enrichment.csv  enrichment scan, all motifs, all clusters
results/all_clusters_motif_genes.csv genes carrying each motif
results/all_clusters_denovo.csv  enriched 6-mers and spaced dyads
                                 (4-N10..20-4), an independent check
results/clusterN/                per cluster:
  meme.txt / meme.html           MEME output (html is human-readable)
  streme.txt / streme.html       STREME output
  tomtom_*_vs_PRODORIC.tsv       Tomtom matches
  sea_known_motifs_PRODORIC.tsv  SEA known-motif enrichment
  target_promoters.fasta         the promoters searched
  motif_enrichment_scan.csv      enrichment scan for that cluster

NOTES
- Positions are relative to the start codon, or to the published TSS for
  TSS-anchored promoters (+50 / +30 windows also capture the Shine-Dalgarno
  sequence; motifs at -10 to -12 bp in clusters 3, 6 and 8 are ribosome
  binding sites, not regulatory elements).
- Expression data used to call operons are provided in Supplementary Data 1.

TO RERUN
  conda activate <env with MEME Suite 5.5.9>
  python code/cluster_motif_pipeline.py --work-dir <folder with annotation,
         expression, clusters.csv, genome, karunker2013_TableS2.csv and
         motif_databases/PROKARYOTE/prodoric_2021.9.meme>
