# Nucleoid size and protein localization in antibiotic-treated attack-phase cells

Source data for **Figure 3A–B** of van Raaphorst et al. (Nature Microbiology revision R1).

Attack-phase *B. bacteriovorus* cells were imaged after 4 h of incubation without antibiotic (Control),
with 600 µg/mL chloramphenicol (Cm), or with 150 µg/mL rifampicin (Rif). The nucleoid was stained with DAPI.

| Strain | Labeled protein | Figure panel |
|---|---|---|
| GL1027 | RplA-mCherry (ribosomal protein L1) | Fig. 3A |
| GL1026 | RpoC-msfGFP (RNA polymerase) | Fig. 3B |

## Files

| File | Contents | Used in |
|---|---|---|
| `NCratios_antibiotics.csv` | Cell area, nucleoid area and N/C ratio, one row per nucleoid | Violin plots of the N/C ratio |
| `profiles2D_antibiotics.csv` | Median fluorescence of the labeled protein on a grid over the length and width of the aligned cells | Median fluorescence profiles (cell shapes) |
| `profiles2D_cell_outlines.csv` | Outlines of the cells drawn over the median profiles | Same |
| `lineplots_antibiotics.csv` | Mean DAPI and protein fluorescence along the cell length axis, normalized 0–1 | Line plots |

**CSV format:** all files use **`;` as the separator and `,` as the decimal mark** (R `write.csv2` format).
Read them with `read.csv2()` or `readr::read_csv2()` in R, or `pandas.read_csv(f, sep=";", decimal=",")` in Python.

Pixel size: 0.0659409 µm/pixel. Coordinates in pixels can be converted to µm by multiplying by this value.

## How the data were made

Cells were segmented from phase-contrast images with the Oufti cell detection tool. Nucleoids were segmented from
the DAPI images with Oufti object detection. Oufti output and TIFF images were turned into data frames with the
R package bactMAP (`extr_Oufti`, `extr_OriginalStack`, `extr_OriginalCells`). For the fluorescence profiles,
each cell's pixels were rotated so the cell's long axis lies along the x axis and the cell centre sits at (0, 0).
Plots were made with ggplot2.

### `NCratios_antibiotics.csv`

| Column | Meaning |
|---|---|
| `strain` | GL1026 or GL1027 |
| `condition` | `Control`, `Cm` or `Rif` |
| `frame` | Image number |
| `cell` | Cell number within the image |
| `obID` | Nucleoid identifier (`frame_cell_object`) |
| `obnum` | Number of the nucleoid within its cell |
| `area_um` | Cell area (µm²) |
| `obarea_um` | Nucleoid area (µm²) |
| `NC` | N/C ratio, `obarea_um / area_um` |

Cells with more than one nucleoid have one row per nucleoid. Cells in which no nucleoid was detected have one row with
`NA` for `obnum`, `obarea_um` and `NC`. The figure shows the N/C ratio of all nucleoids, on a y axis limited to 0–1.

Number of nucleoids with an N/C ratio (and mean ± SD):

| Strain | Control | Cm | Rif |
|---|---|---|---|
| GL1026 (RpoC-msfGFP) | 3297 (0.66 ± 0.13) | 9252 (0.60 ± 0.13) | 6064 (0.55 ± 0.14) |
| GL1027 (RplA-mCherry) | 1984 (0.57 ± 0.23) | 9518 (0.65 ± 0.15) | 5999 (0.51 ± 0.16) |

### `profiles2D_antibiotics.csv`

Pixel intensities of all cells of a condition were pooled, with each cell centred and aligned. Positions were
rounded to a 0.5-pixel grid, and the intensities in each grid square were summarized.

| Column | Meaning |
|---|---|
| `strain` | GL1026 or GL1027 |
| `signal` | Labeled protein: RpoC-msfGFP or RplA-mCherry |
| `condition` | `Control`, `Cm` or `Rif` |
| `X_rot`, `Y_rot` | Position along the cell length (x) and width (y) axes, in pixels, with the cell centre at (0, 0) |
| `medval` | Median intensity (plotted as fill colour) |
| `meanval`, `sdval` | Mean and SD of the intensity |
| `npix` | Number of distinct pixel intensities in the grid square (plotted as transparency) |
| `maxnpix` | Highest `npix` of the condition |

Only grid squares with `npix × 4 > maxnpix` are included, as in the figure. Colour scales in the figure run
black → colour → white, with the colour at the midpoint: green (#bfff00) for RpoC-msfGFP, with the midpoint at
3300 (Control, Rif) or 2800 (Cm); orange (#D55E00) for RplA-mCherry, with the midpoint at 5000.

### `profiles2D_cell_outlines.csv`

Cell outlines drawn in white (alpha 0.02) over the median profiles: all cells numbered below 200 in image 1 of each
condition, in the same aligned coordinates (pixels).

| Column | Meaning |
|---|---|
| `strain`, `condition`, `frame`, `cell` | Which cell |
| `X_rot`, `Y_rot` | Outline coordinates in pixels, cell centre at (0, 0) |

### `lineplots_antibiotics.csv`

Mean fluorescence along the long axis of the cell, taken from a 3-pixel-wide line through the middle of each cell:

1. Each cell's length was divided into 16 equal bins. Only pixels within 1.5 pixels of the cell's midline were used.
   Pixel intensities were averaged per bin.
2. Half of the cells of each condition, chosen at random, were mirrored along the length axis, to remove any
   orientation bias.
3. Bins were averaged over all cells of a condition. Bin positions were converted to µm using the mean cell length
   of that condition.
4. Each mean profile was min–max scaled to 0–1, separately per signal and condition.

| Column | Meaning |
|---|---|
| `strain` | GL1026 or GL1027 |
| `signal` | `DAPI` or the labeled protein (RpoC-msfGFP or RplA-mCherry) |
| `condition` | `Control`, `Cm` or `Rif` |
| `X_bin` | Bin number along the cell length (1–16) |
| `position_um` | Bin centre in µm from midcell (x axis in the figure) |
| `mean_value` | Mean intensity in the bin, averaged over cells |
| `sd_value` | SD of `mean_value` between cells |
| `sem` | Standard error of the mean, `sd_value / sqrt(n_cells)` |
| `n_cells` | Number of cells |
| `mean_length` | Mean cell length of the condition, in pixels |
| `mean_norm` | `mean_value` scaled to 0–1 (y axis in the figure) |
| `sd_norm`, `sem_norm` | `sd_value` and `sem` on the same 0–1 scale |
