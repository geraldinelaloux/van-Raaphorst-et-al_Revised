# Nucleocytoplasmic (N/C) ratio and fluorescence profile data

Source data for **Figure 2E–F** and **Supplementary Figure S6B–C** of van Raaphorst et al.
(compaction/expression manuscript, Nature Microbiology revision R1).

*B. bacteriovorus* cells producing HUα-msfGFP and cytoplasmic tdTomato were imaged during the
predatory cycle on *E. coli* at 0, 20, 50, 90, 120, 260 and 360 min after mixing (T0–T360) and stained with DAPI.
DAPI marks the nucleoid in Figure 2. HUα-msfGFP is used as an alternative nucleoid marker in Figure S6.

## Files

| File | Contents | Used in |
|---|---|---|
| `NCratios_cells.csv` | One row per cell, per channel | Fig. 2E (DAPI), Fig. S6B (GFP) |
| `summary_NCratios.csv` | Mean, median and SD of each measurement per channel and time point | Means and n in the Fig. 2E and S6B legends |
| `kstest_DAPI.csv` | Pairwise Kolmogorov–Smirnov tests of the N/C ratio, DAPI | Star in Fig. 2E |
| `kstest_GFP.csv` | Same, HUα-msfGFP | Star in Fig. S6B |
| `lineplots_all.csv` | Fluorescence profiles along the long axis of the median cell. All 21 profiles (7 time points × 3 channels) are combined in this file | Fig. 2F top (DAPI, tdTomato), Fig. S6C top (HUα-msfGFP, tdTomato) |

**CSV format:** all CSV files use **`;` as the separator and `,` as the decimal mark** (R `write_csv2` /
`write.csv2` format). Read them with `read.csv2()` or `readr::read_csv2()` in R, or `pandas.read_csv(f, sep=";", decimal=",")` in Python.

## How the data were made

1. Cells were segmented from phase contrast with MiSiC. Nucleoids were segmented from the DAPI and the GFP images.
2. MicrobeJ (binary-mask ROI option) measured cell and nucleoid ("object") shapes. Its output was read into R with
   bactMAP (`extr_MicrobeJ`) and combined with `combineDataframes`.
3. Pixel size is 0.0659409 µm/pixel. For some time points MicrobeJ exported values in pixels. In those cases, areas
   (and T20 DAPI cell lengths) were converted to µm in R: T0 and T360 (both channels) and T20 (GFP areas, DAPI cell length).
4. All nucleoid objects within a cell were combined: summed area, maximum object number, mean width and length.
   **N/C ratio = total nucleoid area / cell area.**
5. Cells shorter than 0.3 µm (`max_um <= 0.3`) were removed.
6. Kolmogorov–Smirnov tests (`ks.test`) compared the N/C distributions between every pair of time points, separately per channel.
   This test was chosen because sample sizes differ a lot and the distributions are not symmetrical.

### Columns: `NCratios_cells.csv`

| Column | Meaning |
|---|---|
| `cell` | Cell number within the frame (from MicrobeJ) |
| `frame` | Image/frame number |
| `channel` | Nucleoid marker used: `DAPI` or `GFP` (HUα-msfGFP) |
| `condition` | Time point after mixing with prey (T0–T360, minutes) |
| `area` | Cell area (µm²) |
| `max_um` | Cell length (µm) |
| `obarea` | Total nucleoid area in the cell (µm²) |
| `obnum` | Number of nucleoid objects in the cell |
| `NC` | N/C ratio, `obarea / area` |

`NA` in the nucleoid columns means no nucleoid was detected in that cell.

**Note on the plots:** the sina/box plots in Fig. 2E and S6B show a filtered random sample for display:
cells with `area > 0.4`, `0.1 < obarea < area`, and 290 random cells per time point.
The means, SDs and n in the figure legends and in `summary_NCratios.csv` use all cells in this file.

### Columns: `summary_NCratios.csv`

One row per `channel` × `condition`. For each measurement in the table above, there are `<measure>_mean`,
`<measure>_median` and `<measure>_sd` columns (NA values excluded). `n_samples` is the number of cells.

### Columns: `kstest_DAPI.csv` / `kstest_GFP.csv`

| Column | Meaning |
|---|---|
| `P` | p-value of the two-sample KS test on the N/C ratio |
| `D` | KS statistic D |
| `C1`, `C2` | The two time points compared |

Each pair appears in both directions (C1 vs C2 and C2 vs C1). Self-comparisons (P = 1) were removed.

### Columns: `lineplots_all.csv`

These profiles were measured along the long axis of the straightened median cell image at each time point
(Fiji *Plot Profile*).

| Column | Meaning |
|---|---|
| `condition` | Time point (T0–T360) |
| `channel` | Imaging channel: `DAPI`, `GFP` or `mcherry` |
| `signal` | What the channel shows: DAPI (DNA), HUα-msfGFP, or tdTomato (cytoplasm, imaged in the mCherry channel) |
| `point` | Position index along the line |
| `distance` | Distance along the line, as exported by Fiji (column `Distance_(pixels)`). Integer pixels for all time points except T0, where the step is 0.1343 |
| `gray_value` | Raw mean gray value at that position |
| `rel_location` | `distance` scaled to 0–1 (relative location along the cell length, the x axis in the figures) |
| `rel_intensity` | `gray_value` min–max scaled to 0–1 within each profile (the y axis in the figures) |
