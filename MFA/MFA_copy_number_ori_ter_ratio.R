#################### Setup ####################
# Adjust paths to system
# Script assumes the root location to be the location of this script!
scripts_dir <- "R/"   # folder with the Osam_MFA_*.R helper scripts, relative to this script
source(paste0(scripts_dir, "Osam_MFA_Install_Packages.R"))
source(paste0(scripts_dir, "Osam_MFA_functions_Version_F1.R"))

reference_genome_path <- "genome/HD100_ori_center.fa"
hicstuff_dir <- "hicstuff_out"               # folder containing one subfolder per sample
savingPath   <- "MFA_plots/"

# All samples, with the time-point labels shown in the plot (panels are ordered by the number)
time_labels <- c(FO69 = "T0", FO52 = "T20", FO53 = "T50", FO54 = "T90",
                 FO55 = "T120", FO56 = "T260", FO70 = "T360")

# Non-replicating samples forming the control pool.
# Every sample is divided by the pool; pool members are divided by the pool WITHOUT themselves
# (leave-one-out), so every panel is compared to an independent non-replicating control.
nonreplicating <- c("FO69", "FO52", "FO70")

bin            <- 5000      # bin size (bp); larger bins reduce noise (MFA gradients span Mbp)
control_smooth <- 1         # smooth the control over this many bins (running median, odd number; 1 = none)
s              <- 0.1       # loess span (larger = smoother trend line)
bin_stat       <- "median"  # "median" or "mean": how positions are summarized within each bin
robust_fit     <- TRUE      # robust loess: iteratively down-weights outlying bins

genome_length <- get_genome_length(reference_genome_path)
ori_position  <- genome_length / 2   # genome is ori-centered: origin in the middle
n_bins <- floor(genome_length / bin)
bin_positions <- (1:n_bins) * bin - bin / 2

#################### Helper functions ####################
# Read one depth file; returns depth for every position 1..genome_length
# (positions missing from the samtools depth output had no reads -> 0)
read_depth <- function(smp) {
  depth_file <- file.path(hicstuff_dir, smp, "HiC_2_MFA", paste0("depth_", smp, "_HiC.txt"))
  if (!file.exists(depth_file)) stop("File not found: ", depth_file)
  message("Reading ", smp)
  raw <- read.table(depth_file, colClasses = c("NULL", "integer", "numeric"),
                    col.names = c("chrom", "position", "depth"))
  raw <- raw[raw$position <= genome_length, ]
  depth <- numeric(genome_length)
  depth[raw$position] <- raw$depth
  message("  mean depth ", smp, ": ", round(mean(depth), 1), "x")
  depth
}

# Normalize a sample to its own genome-wide mean (= 1), then bin it
normalized_bins <- function(smp) {
  depth <- read_depth(smp)
  depth <- depth / mean(depth)
  m <- matrix(depth[1:(n_bins * bin)], nrow = bin)
  if (bin_stat == "median") apply(m, 2, median) else colMeans(m)
}

# Divide sample bins by control bins, return log2 ratio + robust loess fit
ratio_to_control <- function(sample_bins, control_bins, name) {
  ratio <- sample_bins / control_bins
  ratio[!is.finite(ratio) | ratio <= 0] <- NA   # bins with 0 reads in sample or control
  df <- data.frame(position = bin_positions, log2_ratio = log2(ratio), sample = name)
  fit <- loess(log2_ratio ~ position, data = df, span = s, na.action = na.exclude,
               family = if (robust_fit) "symmetric" else "gaussian")
  df$fit <- predict(fit, data.frame(position = bin_positions))
  df
}

#################### Normalize all samples ####################
all_bins <- sapply(names(time_labels), normalized_bins)   # one column per sample

make_control <- function(cols) {
  ctl <- rowMeans(all_bins[, cols, drop = FALSE])
  if (control_smooth > 1) ctl <- runmed(ctl, control_smooth, endrule = "median")
  ctl
}

#################### Analysis + plot for one control strategy ####################
# control_of: function that returns, for a sample, the sample(s) to use as its control
# tag:        short name used in the plot title and output file names
run_mfa <- function(control_of, tag, title) {
  message("\n=== ", title, " ===")
  
  # Every sample vs. its control
  results <- list()
  for (smp in names(time_labels)) {
    ctl_samples <- control_of(smp)
    message(time_labels[[smp]], " divided by control: ", paste(time_labels[ctl_samples], collapse = " + "))
    results[[smp]] <- ratio_to_control(all_bins[, smp], make_control(ctl_samples), time_labels[[smp]])
  }
  MFA_all <- do.call(rbind, results)
  tp_number <- as.numeric(sub("^T", "", time_labels))
  MFA_all$sample <- factor(MFA_all$sample, levels = time_labels[order(tp_number)])
  
  # Noise per panel: robust SD of the log2 ratio (lower = cleaner)
  noise <- aggregate(log2_ratio ~ sample, data = MFA_all, FUN = mad)
  colnames(noise)[2] <- "noise_MAD"
  print(noise)
  
  # ori/ter ratio per sample from a robust linear fit of log2 ratio vs. distance from ori
  # (both arms together). ori/ter = 2^(-slope * distance from ori to ter).
  # Unlike max/min of the loess curve, this is not inflated by noise: a non-replicating
  # sample gives ~1 (and can fall slightly below 1).
  MFA_all$linfit <- NA
  ori_ter <- data.frame()
  for (sm in levels(MFA_all$sample)) {
    idx  <- which(MFA_all$sample == sm)
    d    <- MFA_all[idx, ]
    d$dist <- abs(d$position - ori_position)
    m    <- MASS::rlm(log2_ratio ~ dist, data = d, na.action = na.exclude, maxit = 100)
    MFA_all$linfit[idx] <- predict(m, newdata = d)
    ori_ter <- rbind(ori_ter, data.frame(sample = sm,
                                         ori_ter_ratio = 2^(-coef(m)[["dist"]] * max(d$dist))))
  }
  print(ori_ter)
  
  # Facet plot
  p <- ggplot(MFA_all, aes(position, log2_ratio)) +
    geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
    geom_vline(xintercept = ori_position, color = "grey50", linetype = "dashed") +
    geom_point(alpha = 0.3, size = 0.6, color = "black", na.rm = TRUE) +
    geom_line(aes(y = fit), color = "red", linewidth = 0.8, na.rm = TRUE) +
    facet_wrap(~ sample, nrow = 1) +
    # data stay in genome coordinates; only the tick labels show distance from ori
    scale_x_continuous(breaks = ori_position + c(-1e6, 0, 1e6),
                       labels = function(x) (x - ori_position) / 1e6) +
    xlab("Distance from origin of replication (Mbp)") +
    ylab("log2 relative copy number") +
    ggtitle(title) +
    theme_minimal()
  print(p)
  
  dir.create(savingPath, showWarnings = FALSE)
  ggsave(file.path(savingPath, paste0("MFA_facet_", tag, ".pdf")), p,
         width = 3 * nlevels(MFA_all$sample), height = 4)
  write.csv(MFA_all, file.path(savingPath, paste0("MFA_log2ratio_", tag, ".csv")), row.names = FALSE)
  write.csv(ori_ter, file.path(savingPath, paste0("MFA_ori_ter_ratios_", tag, ".csv")), row.names = FALSE)
  invisible(list(data = MFA_all, ori_ter = ori_ter, noise = noise, plot = p))
}

#################### Version 1: pooled leave-one-out control ####################
# Every sample divided by the mean of T0, T20 and T360 (without itself)
pooled <- run_mfa(function(smp) setdiff(nonreplicating, smp),
                  tag = "pooled_control",
                  title = "Control: T0 + T20 + T360 (leave-one-out)")

#################### Version 2: T20 as control ####################
# Every sample divided by T20; T20 itself divided by T0 + T360
t20_id <- names(time_labels)[time_labels == "T20"]
t20 <- run_mfa(function(smp) if (smp == t20_id) setdiff(nonreplicating, t20_id) else t20_id,
               tag = "T20_control",
               title = "Control: T20 (T20 itself: T0 + T360)")

