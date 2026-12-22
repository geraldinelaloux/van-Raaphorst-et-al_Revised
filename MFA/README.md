# Relative DNA copy number (MFA) and ori/ter ratios from Hi-C coverage

Source data and code for **Figure 2D** of van Raaphorst et al. (Nature Microbiology revision R1).

Marker frequency analysis (MFA): during DNA replication, loci near the origin (ori) are present in more copies than
loci near the terminus (ter). The sequencing depth of the Hi-C libraries along the chromosome was used to estimate the
relative copy number of each locus at each time point of the predatory cycle (T0–T360, minutes after mixing with prey).

## Files

| File | Contents |
|---|---|
| `HiC2MFA_Mapper.sh` | Bash script: merges the forward and reverse read alignments of one hicstuff run, sorts them, and writes the sequencing depth of each position of the genome (`depth_<sample>_HiC.txt`) |
| `MFA_copy_number_ori_ter_ratio.R` | R script: bins and normalizes the depth files, calculates the log2 relative copy number and the ori/ter ratio of each time point, and makes the plot |
| `MFA_log2ratio_T20_control.csv` | Log2 relative copy number per 5-kb bin per time point (Fig. 2D) |
| `MFA_ori_ter_ratios_T20_control.csv` | ori/ter ratio per time point |

**CSV format:** both CSV files use **`;` as the separator and `,` as the decimal mark** (R `write.csv2` format).
Read them with `read.csv2()` or `readr::read_csv2()` in R, or `pandas.read_csv(f, sep=";", decimal=",")` in Python.
(The R script itself writes them with `,` as the separator; they were converted afterwards for consistency with the other data files.)

## Samples

| Hi-C library | Time point |
|---|---|
| FO69 | T0 |
| FO52 | T20 |
| FO53 | T50 |
| FO54 | T90 |
| FO55 | T120 |
| FO56 | T260 |
| FO70 | T360 |

## How the data were made

1. **Alignment.** Hi-C reads were aligned with hicstuff to an ori-centred version of the *B. bacteriovorus* HD100 genome
   (the sequence rotated so the origin of replication sits in the middle, at position genome length / 2).
2. **Depth.** `HiC2MFA_Mapper.sh -n <sample> -f <hicstuff output folder>` merged hicstuff's `<sample>.for.bam` and
   `<sample>.rev.bam` (samtools merge), sorted them (samtools sort), and wrote the depth of every position
   (`samtools depth -d 1000000`). Requires samtools.
3. **Normalization and binning.** In `MFA_copy_number_ori_ter_ratio.R`, each sample's depth was divided by its own
   genome-wide mean, then summarized per 5-kb bin (median of the positions in the bin).
4. **Relative copy number.** Each sample was divided by a non-replicating control and log2-transformed.
   Figure 2D uses the **T20 control**: all time points were divided by T20, and T20 itself was divided by the mean of
   T0 and T360. Bins with no reads in the sample or the control are `NA`. A robust loess curve (span 0.1) was fitted
   per time point.
5. **ori/ter ratio.** A robust linear fit (`MASS::rlm`) of the log2 ratio against the distance from ori (both arms
   together) gives the slope; ori/ter = 2^(−slope × distance from ori to ter). A non-replicating sample gives ~1.

The R script also produces a second version, with every sample divided by the mean of T0, T20 and T360 (leaving
out the sample itself). That version is not used in the figure and is not included here.

**Running the R script:** it uses `get_genome_length()` from `Osam_MFA_functions_Version_F1.R` and loads packages via
`Osam_MFA_Install_Packages.R` (seqinr, ggplot2, reshape2, ggrepel),it also needs MASS.
Set `scripts_dir`, `reference_genome_path` and `hicstuff_dir` at the top of the script to your own paths.

### Columns: `MFA_log2ratio_T20_control.csv`

| Column | Meaning |
|---|---|
| `position` | Bin centre on the ori-centred genome (bp). The origin is at the genome midpoint, 1,891,473.5 bp (genome length 3,782,947 bp); subtract it to get the distance from ori, as on the x axis of the figure |
| `log2_ratio` | Log2 relative copy number (sample / control) in the bin; points in the figure |
| `sample` | Time point (T0–T360) |
| `fit` | Robust loess fit of `log2_ratio` (red line in the figure) |
| `linfit` | Robust linear fit against the distance from ori, used for the ori/ter ratio |

### Columns: `MFA_ori_ter_ratios_T20_control.csv`

| Column | Meaning |
|---|---|
| `sample` | Time point |
| `ori_ter_ratio` | ori/ter copy-number ratio from the linear fit |
