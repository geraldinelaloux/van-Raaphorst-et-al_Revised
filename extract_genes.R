#!/usr/bin/env Rscript

# extract_genes.R -- pull features from a GenBank/NCBI GFF3 that fall in a
# coordinate span. Works as a command-line script or as a sourced function.
#
#   Rscript extract_genes.R <gff> <start> <end> [options]
#
# Options:
#   --origin=<bp>    base that offset 0 refers to; default 0, i.e. plain
#                    chromosome coordinates. Set to the oriC coordinate to
#                    work in origin-relative coordinates.
#   --length=<bp>    replicon length, if the GFF has no ##sequence-region
#   --seqid=<id>     sequence/contig to query (required only if >1 in the file)
#   --type=<t>       feature type, default "gene" (try CDS, tRNA, rRNA, ...)
#   --mode=<m>       "overlap" (default) keeps partial hits; "within" keeps
#                    only features fully contained in the span
#   --out=<file>     write TSV here; default prints to stdout
#
# COORDINATES
#   start and end are signed offsets from --origin, so negatives count
#   backwards around the circle: -902000 is 902 kb anticlockwise of the
#   origin, i.e. near the far end of the chromosome. Values beyond the
#   replicon length wrap too. With the default --origin=0 a plain positive
#   number is just an ordinary chromosome coordinate, so old calls still work.
#
# Examples:
#   Rscript extract_genes.R chr.gff3 1 44000              # first 44 kb
#   Rscript extract_genes.R chr.gff3 -22000 22000         # 44 kb across oriC
#   Rscript extract_genes.R chr.gff3 -902000 -880000      # a 22 kb window at -902 kb
#   Rscript extract_genes.R chr.gff3 -20000 20000 --origin=1234567 --out=w.tsv
#
# Output carries an offset column in the same signed frame as the query, so
# results come back in the coordinate system you put in.

suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
})

# safe accessor: returns NA vector when a GFF attribute column is absent
.col <- function(gr, name) {
  if (name %in% names(mcols(gr))) {
    v <- mcols(gr)[[name]]
    if (is(v, "List")) v <- vapply(v, function(x) paste(x, collapse = ","), "")
    as.character(v)
  } else {
    rep(NA_character_, length(gr))
  }
}

# fold any signed/out-of-range position back into 1..len
.wrap <- function(pos, len) ((pos - 1) %% len) + 1

# minimal signed distance from origin, negative = anticlockwise
.offset <- function(pos, origin, len) {
  d <- (pos - origin) %% len
  ifelse(d > len / 2, d - len, d)
}

.replicon_length <- function(gr, seqid, override = NULL) {
  if (!is.null(override)) return(as.numeric(override))
  len <- suppressWarnings(seqlengths(gr)[[seqid]])
  if (is.null(len) || is.na(len)) {
    len <- max(GenomicRanges::end(gr))
    warning("No ##sequence-region length in the GFF; using the last annotated ",
            "base (", len, ") as the replicon length. Pass --length= to be exact.",
            call. = FALSE)
  }
  as.numeric(len)
}

extract_genes <- function(gff, start, end, origin = 0, replicon_length = NULL,
                          seqid = NULL, type = "gene",
                          mode = c("overlap", "within")) {
  
  mode <- match.arg(mode)
  gr <- import(gff)
  
  # --- pick the replicon -------------------------------------------------
  ids <- unique(as.character(seqnames(gr)))
  if (is.null(seqid)) {
    if (length(ids) > 1L)
      stop("File holds ", length(ids), " sequences; pass --seqid=<one of: ",
           paste(head(ids, 5), collapse = ", "), ">")
    seqid <- ids[1L]
  } else if (!seqid %in% ids) {
    stop("seqid '", seqid, "' not found. Available: ",
         paste(head(ids, 10), collapse = ", "))
  }
  gr  <- gr[seqnames(gr) == seqid]
  len <- .replicon_length(gr, seqid, replicon_length)
  
  # --- resolve signed offsets to real coordinates ------------------------
  if (end - start >= len)
    stop("Span of ", end - start, " bp is at least the replicon length (", len, ").")
  if (end < start)
    stop("end (", end, ") is before start (", start, ") in the same frame; ",
         "to cross the origin use a negative start, e.g. -22000 22000.")
  
  from <- .wrap(origin + start, len)
  to   <- .wrap(origin + end,   len)
  message("Query ", start, "..", end, " (origin ", origin, ") -> ",
          seqid, ":", from, "-", to,
          if (from > to) " [wraps the origin]" else "")
  
  # --- build the query span (two ranges if it wraps) ---------------------
  query <- if (from <= to) {
    GRanges(seqid, IRanges(from, to))
  } else {
    GRanges(seqid, IRanges(c(from, 1L), c(len, to)))
  }
  
  # --- subset ------------------------------------------------------------
  feats <- gr[.col(gr, "type") == type]
  if (!length(feats))
    stop("No features of type '", type, "'. Types present: ",
         paste(unique(.col(gr, "type")), collapse = ", "))
  
  hits <- feats[unique(queryHits(
    findOverlaps(feats, query, type = if (mode == "within") "within" else "any")
  ))]
  
  # --- NCBI puts /product on the CDS, not the gene: pull it across -------
  product <- .col(hits, "product")
  if (all(is.na(product)) && type == "gene") {
    cds <- gr[.col(gr, "type") == "CDS"]
    product <- .col(cds, "product")[match(.col(hits, "locus_tag"),
                                          .col(cds, "locus_tag"))]
  }
  
  res <- data.frame(
    seqid     = as.character(seqnames(hits)),
    start     = GenomicRanges::start(hits),
    end       = GenomicRanges::end(hits),
    width     = width(hits),
    strand    = as.character(strand(hits)),
    offset    = .offset(GenomicRanges::start(hits), origin, len),
    locus_tag = .col(hits, "locus_tag"),
    gene      = .col(hits, "gene"),
    biotype   = .col(hits, "gene_biotype"),
    product   = product,
    stringsAsFactors = FALSE
  )
  res$offset_kb <- round(res$offset / 1000, 2)
  
  # order along the query window, not along the chromosome, so a span that
  # wraps the origin still reads left to right
  res[order(res$offset), c(1:6, 11, 7:10)]
}

# --------------------------------------------------------------------------
# command-line wrapper
# --------------------------------------------------------------------------
if (!interactive() && sys.nframe() == 0L) {
  
  args  <- commandArgs(trailingOnly = TRUE)
  flags <- grepl("^--", args)
  pos   <- args[!flags]
  
  if (length(pos) < 3L) {
    cat("Usage: Rscript extract_genes.R <gff> <start> <end>",
        "[--origin=BP] [--length=BP] [--seqid=ID] [--type=gene]",
        "[--mode=overlap|within] [--out=FILE]\n")
    quit(status = 1L)
  }
  
  opt <- sub("^--[^=]+=?", "", args[flags])
  names(opt) <- sub("^--([^=]+).*", "\\1", args[flags])
  get_opt <- function(k, default = NULL)
    if (!is.null(opt[[k]]) && nzchar(opt[[k]])) opt[[k]] else default
  get_num <- function(k, default = NULL) {
    v <- get_opt(k)
    if (is.null(v)) default else as.numeric(v)
  }
  
  res <- extract_genes(
    gff    = pos[1L],
    start  = as.numeric(pos[2L]),
    end    = as.numeric(pos[3L]),
    origin = get_num("origin", 0),
    replicon_length = get_num("length"),
    seqid  = get_opt("seqid"),
    type   = get_opt("type", "gene"),
    mode   = get_opt("mode", "overlap")
  )
  
  out <- get_opt("out")
  if (is.null(out)) {
    print(res, row.names = FALSE, right = FALSE)
  } else {
    write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
    message(nrow(res), " features written to ", out)
  }
}