#!/usr/bin/env python3
"""
Per-cluster promoter motif pipeline for B. bacteriovorus HD100 (NC_005363.1).

Runs the whole analysis for EVERY co-expression cluster in turn, so motifs that
are specific to one cluster stand out against the others.

What it does per cluster
  1. calls operons from strand / intergenic gap / expression correlation
  2. builds promoter windows, anchored on published TSSs (Karunker et al. 2013)
     where available and on the start codon otherwise
  3. runs STREME, MEME, SEA and Tomtom from the MEME suite (skippable)
  4. scans every promoter with:
       - the motifs discovered in that cluster
       - a FliA (sigma28) PWM built from the 92 published FliA promoters
       - any extra PWMs given in --extra-motifs (e.g. PRODORIC Sigma54)
  5. tests target-vs-background enrichment (Fisher) and site positioning
  6. writes per-cluster tables plus a cross-cluster summary

Run it in the conda environment that has the MEME suite:
    conda activate meme
    pip install pandas numpy scipy matplotlib          # if missing
    python cluster_motif_pipeline.py --work-dir .

Useful flags
    --clusters cluster1 cluster5     only these clusters
    --skip-meme                      PWM scanning / reporting only, no discovery
    --threads 4                      parallel MEME-suite runs
"""

from __future__ import annotations

import argparse
import math
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

# ---------------------------------------------------------------------------
# defaults (override on the command line)
# ---------------------------------------------------------------------------

DEFAULTS = dict(
    annotation="annotations.csv",            # semicolon-separated
    expression="vst_all_genes_all_timpoints.tsv",
    clusters="clusters.csv",                 # gene_id,cluster
    genome="NC_005363.1.fasta",
    published_tss="karunker2013_TableS2.csv",
    motif_db="motif_databases/PROKARYOTE/prodoric_2021.9.meme",
    out_dir="cluster_motif_runs",
    operon_max_gap=50,
    operon_min_r=0.8,
    win_up=300,       # start-codon-anchored window
    win_down=50,
    tss_win_up=150,   # TSS-anchored window
    tss_win_down=30,
    tss_max_distance=500,
    streme_nmotifs=8,
    meme_nmotifs=4,
    motif_minw=6,
    motif_maxw=24,
    fpr=1e-4,         # per-promoter false-positive rate for PWM scanning
)

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
COMP = str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB")
ALPHA = "ACGT"


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------

def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        elif line:
            buf.append(line.upper())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def write_fasta(path, seqs: dict[str, str]) -> None:
    with open(path, "w") as fh:
        for name, s in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + "\n")


def log(msg: str) -> None:
    print(msg, flush=True)


# ---------------------------------------------------------------------------
# PWMs
# ---------------------------------------------------------------------------

@dataclass
class Motif:
    name: str
    pwm: np.ndarray          # (L, 4) probabilities
    source: str = ""
    consensus: str = ""

    @property
    def length(self) -> int:
        return self.pwm.shape[0]

    def log_odds(self, bg: np.ndarray) -> np.ndarray:
        p = (self.pwm + 1e-3) / (self.pwm + 1e-3).sum(axis=1, keepdims=True)
        return np.log2(p / bg[None, :])


def consensus_of(pwm: np.ndarray) -> str:
    return "".join(ALPHA[i] for i in pwm.argmax(axis=1))


def motif_from_sequences(seqs: list[str], name: str, source="") -> Motif:
    """PWM from equal-length aligned sequences."""
    L = len(seqs[0])
    counts = np.ones((L, 4))                    # Laplace pseudocount
    for s in seqs:
        for i, ch in enumerate(s.upper()):
            if ch in ALPHA:
                counts[i, ALPHA.index(ch)] += 1
    pwm = counts / counts.sum(axis=1, keepdims=True)
    return Motif(name, pwm, source, consensus_of(pwm))


def motif_from_iupac(pattern: str, name: str, source="") -> Motif:
    rows = []
    for ch in pattern.upper():
        allowed = IUPAC.get(ch, "ACGT")
        rows.append([(0.97 / len(allowed) if b in allowed else 0.01) for b in ALPHA])
    pwm = np.array(rows)
    return Motif(name, pwm / pwm.sum(axis=1, keepdims=True), source, pattern)


def read_meme_motifs(path, source="") -> list[Motif]:
    """Parse MEME minimal format (STREME/MEME output and motif databases)."""
    motifs, text = [], Path(path).read_text(errors="ignore")
    blocks = re.split(r"^MOTIF\s+", text, flags=re.M)[1:]
    for block in blocks:
        header = block.splitlines()[0].split()
        mid = header[0]
        alt = header[1] if len(header) > 1 else ""
        m = re.search(r"letter-probability matrix[^\n]*\n(.*?)(?=\n\s*\n|\nURL|\nMOTIF|\Z)",
                      block, flags=re.S)
        if not m:
            continue
        rows = []
        for line in m.group(1).splitlines():
            vals = line.split()
            if len(vals) >= 4:
                try:
                    rows.append([float(v) for v in vals[:4]])
                except ValueError:
                    break
        if not rows:
            continue
        pwm = np.array(rows)
        pwm = pwm / pwm.sum(axis=1, keepdims=True)
        name = f"{mid}" + (f" ({alt})" if alt and alt != mid else "")
        motifs.append(Motif(name, pwm, source, consensus_of(pwm)))
    return motifs


def scan_sequences(motif: Motif, seqs: dict[str, str], bg: np.ndarray,
                   threshold: float) -> dict[str, tuple[int, str, float]]:
    """Best hit per sequence above `threshold`. Returns {name: (pos, strand, score)}."""
    lo = motif.log_odds(bg)
    L = motif.length
    idx = {b: i for i, b in enumerate(ALPHA)}
    out = {}
    for name, seq in seqs.items():
        best = None
        for strand, s in (("+", seq), ("-", rc(seq))):
            n = len(s)
            if n < L:
                continue
            codes = np.array([idx.get(c, -1) for c in s])
            valid = codes >= 0
            codes[~valid] = 0
            # vectorised sliding window
            windows = np.lib.stride_tricks.sliding_window_view(codes, L)
            ok = np.lib.stride_tricks.sliding_window_view(valid, L).all(axis=1)
            scores = lo[np.arange(L)[None, :], windows].sum(axis=1)
            scores[~ok] = -np.inf
            if scores.size == 0:
                continue
            i = int(scores.argmax())
            sc = float(scores[i])
            pos = i if strand == "+" else n - i - L
            if best is None or sc > best[2]:
                best = (pos, strand, sc)
        if best and best[2] >= threshold:
            out[name] = best
    return out


def score_threshold(motif: Motif, seqs: dict[str, str], bg: np.ndarray,
                    fpr: float, n_shuffle: int = 400, seed: int = 0) -> float:
    """Empirical threshold: the (1-fpr) quantile of best-hit scores on shuffled sequences."""
    rng = np.random.default_rng(seed)
    pool = list(seqs.values())
    sample = [pool[i] for i in rng.integers(0, len(pool), size=min(n_shuffle, len(pool)))]
    shuffled = {}
    for i, s in enumerate(sample):
        arr = np.array(list(s))
        rng.shuffle(arr)
        shuffled[f"s{i}"] = "".join(arr)
    lo = motif.log_odds(bg)
    L = motif.length
    idx = {b: i for i, b in enumerate(ALPHA)}
    best = []
    for s in shuffled.values():
        tops = []
        for strand_seq in (s, rc(s)):
            codes = np.array([idx.get(c, 0) for c in strand_seq])
            if len(codes) < L:
                continue
            windows = np.lib.stride_tricks.sliding_window_view(codes, L)
            tops.append(lo[np.arange(L)[None, :], windows].sum(axis=1).max())
        if tops:
            best.append(max(tops))
    return float(np.quantile(best, 1 - fpr)) if best else 0.0


# ---------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------

def load_inputs(cfg):
    wd = Path(cfg.work_dir)

    annot = pd.read_csv(wd / cfg.annotation, sep=";")
    annot.columns = [c.strip() for c in annot.columns]
    if annot.columns[0].lower().startswith("unnamed") or annot.columns[0] == "":
        annot = annot.iloc[:, 1:]
    annot["gene_description"] = annot["gene_description"].astype(str).str.replace("%2C", ",")
    annot = annot.drop_duplicates("gene_id")

    expr = pd.read_csv(wd / cfg.expression, sep="\t")
    expr = expr.rename(columns={expr.columns[0]: "gene"}).set_index("gene")
    times = sorted({c.split("_")[0] for c in expr.columns},
                   key=lambda t: int(re.sub(r"\D", "", t)))
    mean_expr = pd.DataFrame(
        {t: expr[[c for c in expr.columns if c.startswith(t + "_")]].mean(axis=1)
         for t in times})

    clusters = pd.read_csv(wd / cfg.clusters)
    cols = {c.lower(): c for c in clusters.columns}
    clusters = clusters.rename(columns={cols.get("gene_id", "gene_id"): "gene_id",
                                        cols.get("cluster", "cluster"): "cluster"})
    clusters = clusters[["gene_id", "cluster"]].dropna().drop_duplicates("gene_id")

    genome = next(iter(read_fasta(wd / cfg.genome).values()))

    pub = None
    p = wd / cfg.published_tss
    if p.exists():
        pub = pd.read_csv(p)
        pub = pub[pd.to_numeric(pub["TSS"], errors="coerce").notna()].copy()
        pub["TSS"] = pub["TSS"].astype(int)
    return annot, mean_expr, clusters, genome, pub


def call_operons(annot: pd.DataFrame, mean_expr: pd.DataFrame, cfg) -> pd.DataFrame:
    d = annot[annot.gene_id.str.startswith("BD_RS")].sort_values("gene_start").reset_index(drop=True)
    z = mean_expr.loc[mean_expr.index.intersection(d.gene_id)]
    zz = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1).replace(0, np.nan), axis=0)

    nxt = d.gene_id.shift(-1)
    gap = d.gene_start.shift(-1) - d.gene_end
    same = d.gene_strand == d.gene_strand.shift(-1)
    r = []
    for a, b in zip(d.gene_id, nxt):
        if isinstance(b, str) and a in zz.index and b in zz.index:
            va, vb = zz.loc[a].values, zz.loc[b].values
            r.append(float(np.nanmean(va * vb)))   # == Pearson r on z-scores
        else:
            r.append(np.nan)
    joins = (same & (gap < cfg.operon_max_gap) & (pd.Series(r) > cfg.operon_min_r)).fillna(False)
    d["operon_id"] = (~joins.shift(1, fill_value=False)).cumsum()
    return d


def build_promoters(operons: pd.DataFrame, genome: str, pub, cfg) -> pd.DataFrame:
    """One promoter per operon, anchored on a published TSS when one matches."""
    first = []
    for oid, grp in operons.groupby("operon_id"):
        row = grp.iloc[0] if grp.iloc[0].gene_strand == "+" else grp.iloc[-1]
        first.append(row)
    prom = pd.DataFrame(first).reset_index(drop=True)
    prom["start_codon"] = np.where(prom.gene_strand == "+", prom.gene_start, prom.gene_end)
    prom["anchor"] = prom.start_codon
    prom["up"], prom["down"] = cfg.win_up, cfg.win_down
    prom["window_type"] = "start_codon"
    prom["pub_utr"] = np.nan

    if pub is not None:
        best = {}
        for _, t in pub.iterrows():
            strand = str(t["strand"]).strip()
            cand = prom[prom.gene_strand == strand]
            dist = (cand.start_codon - t["TSS"]) if strand == "+" else (t["TSS"] - cand.start_codon)
            ok = cand[(dist >= 0) & (dist <= cfg.tss_max_distance)]
            if ok.empty:
                continue
            d_ok = dist.loc[ok.index]
            gid = ok.loc[d_ok.idxmin(), "gene_id"]
            if gid not in best or d_ok.min() < best[gid][1]:
                best[gid] = (int(t["TSS"]), float(d_ok.min()))
        if best:
            sel = prom.gene_id.isin(best)
            prom.loc[sel, "anchor"] = prom.loc[sel, "gene_id"].map(lambda g: best[g][0])
            prom.loc[sel, "pub_utr"] = prom.loc[sel, "gene_id"].map(lambda g: best[g][1])
            prom.loc[sel, "up"] = cfg.tss_win_up
            prom.loc[sel, "down"] = cfg.tss_win_down
            prom.loc[sel, "window_type"] = "published_TSS"
        log(f"  {sel.sum() if best else 0} promoters anchored on a published TSS")

    seqs, refs = {}, []
    n = len(genome)
    for _, r in prom.iterrows():
        a, up, down = int(r.anchor), int(r.up), int(r.down)
        if r.gene_strand == "+":
            lo_, hi = max(1, a - up), min(n, a + down)
            s, ref = genome[lo_ - 1:hi], a - lo_
        else:
            lo_, hi = max(1, a - down), min(n, a + up)
            s, ref = rc(genome[lo_ - 1:hi]), hi - a
        seqs[r.gene_id] = s
        refs.append(ref)
    prom["ref_pos"] = refs
    return prom, seqs


def build_fliA_motif(pub, width_up=40) -> Motif | None:
    """PWM from the published FliA promoters, aligned on the TSS (last base)."""
    if pub is None or "promoter_seq_minus50_to_TSS" not in pub.columns:
        return None
    yes = pub[pub["fliA_site"].astype(str).str.startswith("yes")]
    seqs = [s.upper() for s in yes["promoter_seq_minus50_to_TSS"].astype(str)
            if len(s) == 51 and set(s.upper()) <= set("ACGT")]
    if len(seqs) < 20:
        return None
    # keep -40..-1 relative to the TSS: the -35 and -10 boxes live here
    window = [s[51 - 1 - width_up:51 - 1] for s in seqs]
    m = motif_from_sequences(window, "FliA-Karunker", source="published")
    log(f"  FliA PWM built from {len(window)} published promoters: {m.consensus}")
    return m


# ---------------------------------------------------------------------------
# de novo discovery without the MEME suite: enriched k-mers and spaced dyads
# ---------------------------------------------------------------------------

K = 4           # half-site width for dyads
GAPS = range(10, 21)
NCODE = 4 ** K


def _codes(seq: str, k: int) -> np.ndarray:
    idx = {b: i for i, b in enumerate(ALPHA)}
    a = np.array([idx.get(c, -1) for c in seq])
    if len(a) < k:
        return np.empty(0, dtype=np.int64)
    w = np.lib.stride_tricks.sliding_window_view(a, k)
    ok = (w >= 0).all(axis=1)
    mult = 4 ** np.arange(k - 1, -1, -1)
    return np.where(ok, (w * mult).sum(axis=1), -1)


def _canonical_kmer(code: int, k: int) -> str:
    s = "".join(ALPHA[(code >> (2 * (k - 1 - i))) & 3] for i in range(k))
    return min(s, rc(s))


def promoter_features(seq: str):
    """Unique feature ids present in a promoter: 6-mers and K+K spaced dyads."""
    six = _codes(seq, 6)
    six = six[six >= 0]
    six_rc = _codes(rc(seq), 6)
    six_rc = six_rc[six_rc >= 0]
    kmers = np.unique(np.concatenate([six, six_rc]))

    four = _codes(seq, K)
    four_rc = _codes(rc(seq), K)
    dy = []
    for gi, g in enumerate(GAPS):
        for arr in (four, four_rc):
            n = len(arr) - K - g
            if n <= 0:
                continue
            a, b = arr[:n], arr[K + g:K + g + n]
            ok = (a >= 0) & (b >= 0)
            dy.append((a[ok] * NCODE + b[ok]) * len(GAPS) + gi)
    dyads = np.unique(np.concatenate(dy)) if dy else np.empty(0, dtype=np.int64)
    return kmers, dyads


def _pattern_positions(pattern: str, seqs: dict, refs) -> list:
    """Positions of a pattern (N = any) relative to each promoter's anchor."""
    rx = re.compile(pattern.replace("N", "."))
    out = []
    for name, s in seqs.items():
        best = None
        for strand, seq in (("+", s), ("-", rc(s))):
            m = rx.search(seq)
            if m:
                p = m.start() if strand == "+" else len(seq) - m.end()
                if best is None:
                    best = p
        if best is not None:
            out.append(best - refs.get(name, 0))
    return out


def discover(tgt: dict, bgd: dict, cl: str, refs=None, top_n=12) -> pd.DataFrame:
    """Fisher test on presence/absence of every k-mer and dyad."""
    refs = refs if refs is not None else pd.Series(dtype=float)
    feats = {n: promoter_features(s) for n, s in {**tgt, **bgd}.items()}
    rows = []
    for which, size in (("kmer", 4 ** 6), ("dyad", NCODE * NCODE * len(GAPS))):
        i = 0 if which == "kmer" else 1
        ct = np.zeros(size, dtype=np.int32)
        cb = np.zeros(size, dtype=np.int32)
        for n in tgt:
            ct[feats[n][i]] += 1
        for n in bgd:
            cb[feats[n][i]] += 1
        nt, nb = len(tgt), len(bgd)
        # only test features seen in >=5% of target promoters
        cand = np.where(ct >= max(5, 0.05 * nt))[0]
        if cand.size == 0:
            continue
        ft, fb = ct[cand] / nt, cb[cand] / nb
        score = ft / np.maximum(fb, 1 / nb)
        order = cand[np.argsort(-score)][:300]
        seen = set()
        for c in order:
            if which == "kmer":
                label = _canonical_kmer(int(c), 6)
            else:
                gi = int(c) % len(GAPS)
                rest = int(c) // len(GAPS)
                c1, c2 = rest // NCODE, rest % NCODE
                gap = list(GAPS)[gi]
                fwd = _kmer_str(c1) + "N" * gap + _kmer_str(c2)
                label = min(fwd, rc(fwd))     # collapse strand duplicates
            if label in seen:
                continue
            seen.add(label)
            a, b = int(ct[c]), int(cb[c])
            odds, p = fisher_exact([[a, nt - a], [b, nb - b]], alternative="greater")
            pos = _pattern_positions(label, tgt, refs)
            rows.append(dict(cluster=cl, kind=which, pattern=label,
                             target_hit=a, target_n=nt,
                             target_pct=round(100 * a / nt, 1),
                             bg_pct=round(100 * b / nb, 1),
                             odds=round(float(odds), 2), p=p,
                             median_pos=round(float(np.median(pos)), 0) if pos else np.nan,
                             pos_iqr=round(float(np.subtract(*np.percentile(pos, [75, 25]))), 0)
                             if len(pos) > 3 else np.nan))
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows).sort_values("p")
    df["q"] = (df.p * len(df)).clip(upper=1)
    return df[df.q < 0.05].head(top_n)


def _kmer_str(code: int) -> str:
    return "".join(ALPHA[(code >> (2 * (K - 1 - i))) & 3] for i in range(K))


# ---------------------------------------------------------------------------
# MEME suite
# ---------------------------------------------------------------------------

def have_meme() -> bool:
    return all(shutil.which(x) for x in ("streme", "meme", "sea", "tomtom"))


def run_meme_suite(out: Path, cfg) -> None:
    db = Path(cfg.work_dir) / cfg.motif_db
    cmds = [
        ["streme", "--p", "target.fasta", "--n", "background.fasta", "--dna",
         "--minw", str(cfg.motif_minw), "--maxw", str(cfg.motif_maxw),
         "--nmotifs", str(cfg.streme_nmotifs), "--oc", "streme_out"],
        ["meme", "target.fasta", "-dna", "-oc", "meme_out", "-mod", "zoops",
         "-nmotifs", str(cfg.meme_nmotifs), "-minw", str(cfg.motif_minw),
         "-maxw", str(cfg.motif_maxw), "-revcomp", "-markov_order", "2"],
    ]
    for cmd in cmds:
        subprocess.run(cmd, cwd=out, check=False,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if db.exists():
        with open(out / "sea.tsv", "w") as fh:
            subprocess.run(["sea", "--p", "target.fasta", "--n", "background.fasta",
                            "--m", str(db.resolve()), "--text"],
                           cwd=out, stdout=fh, stderr=subprocess.DEVNULL, check=False)
        for src, dst in (("streme_out/streme.txt", "tomtom_streme.tsv"),
                         ("meme_out/meme.txt", "tomtom_meme.tsv")):
            if (out / src).exists():
                with open(out / dst, "w") as fh:
                    subprocess.run(["tomtom", "-no-ssc", "-min-overlap", "5",
                                    "-dist", "pearson", "-evalue", "-thresh", "10",
                                    "-text", src, str(db.resolve())],
                                   cwd=out, stdout=fh, stderr=subprocess.DEVNULL, check=False)


# ---------------------------------------------------------------------------
# per-cluster analysis
# ---------------------------------------------------------------------------

def analyse_cluster(cl, prom, seqs, clusters, operons, annot, extra_motifs, cfg, bg):
    out = Path(cfg.work_dir) / cfg.out_dir / cl
    out.mkdir(parents=True, exist_ok=True)

    genes_t = set(clusters.loc[clusters.cluster == cl, "gene_id"])
    ops_t = set(operons.loc[operons.gene_id.isin(genes_t), "operon_id"])
    labelled = set(clusters.gene_id)
    ops_b = set(operons.loc[operons.gene_id.isin(labelled), "operon_id"]) - ops_t

    tgt = {r.gene_id: seqs[r.gene_id] for _, r in prom.iterrows() if r.operon_id in ops_t}
    bgd = {r.gene_id: seqs[r.gene_id] for _, r in prom.iterrows() if r.operon_id in ops_b}
    if len(tgt) < 10:
        log(f"  {cl}: only {len(tgt)} promoters, skipped")
        return None, None, None

    write_fasta(out / "target.fasta", tgt)
    write_fasta(out / "background.fasta", bgd)

    if not cfg.skip_meme:
        run_meme_suite(out, cfg)

    motifs = list(extra_motifs)
    for f, src in ((out / "streme_out/streme.txt", "STREME"),
                   (out / "meme_out/meme.txt", "MEME")):
        if f.exists():
            for i, m in enumerate(read_meme_motifs(f, src), 1):
                m.name, m.source = f"{src}-{i}", src
                motifs.append(m)

    # promoters anchored on a published TSS are where the FliA PWM was trained,
    # so a second test excludes them to keep the comparison independent
    pub_set = set(prom.loc[prom.window_type == "published_TSS", "gene_id"])

    rows, hit_rows = [], []
    for m in motifs:
        thr = score_threshold(m, bgd, bg, cfg.fpr)
        ht = scan_sequences(m, tgt, bg, thr)
        hb = scan_sequences(m, bgd, bg, thr)
        a, b, nt, nb = len(ht), len(hb), len(tgt), len(bgd)
        odds, p = fisher_exact([[a, nt - a], [b, nb - b]], alternative="greater")

        # independent test: start-codon-anchored promoters only
        nt2 = sum(1 for k in tgt if k not in pub_set)
        nb2 = sum(1 for k in bgd if k not in pub_set)
        a2 = sum(1 for k in ht if k not in pub_set)
        b2 = sum(1 for k in hb if k not in pub_set)
        if nt2 and nb2:
            odds2, p2 = fisher_exact([[a2, nt2 - a2], [b2, nb2 - b2]],
                                     alternative="greater")
        else:
            odds2, p2 = np.nan, np.nan

        refs = prom.set_index("gene_id").ref_pos
        pos_t = [v[0] - refs.get(k, 0) for k, v in ht.items() if k not in pub_set]
        rows.append(dict(
            cluster=cl, motif=m.name, source=m.source, consensus=m.consensus,
            width=m.length, target_hit=a, target_n=nt,
            target_pct=round(100 * a / nt, 1), bg_hit=b, bg_n=nb,
            bg_pct=round(100 * b / nb, 1), odds=round(float(odds), 2), p=p,
            indep_target_pct=round(100 * a2 / nt2, 1) if nt2 else np.nan,
            indep_bg_pct=round(100 * b2 / nb2, 1) if nb2 else np.nan,
            indep_odds=round(float(odds2), 2) if odds2 == odds2 else np.nan,
            indep_p=p2,
            median_pos=float(np.median(pos_t)) if pos_t else np.nan,
            pos_iqr=float(np.subtract(*np.percentile(pos_t, [75, 25]))) if len(pos_t) > 3 else np.nan))
        for k, v in ht.items():
            hit_rows.append(dict(cluster=cl, motif=m.name, promoter_gene=k,
                                 pos_rel=v[0] - refs.get(k, 0), strand=v[1],
                                 score=round(v[2], 2)))

    enr = pd.DataFrame(rows).sort_values("p")
    enr["q"] = (enr.p * len(enr)).clip(upper=1)
    enr.to_csv(out / "motif_enrichment.csv", index=False)

    hits = pd.DataFrame(hit_rows)
    if not hits.empty:
        op_map = operons[["operon_id", "gene_id"]].merge(
            prom[["gene_id", "operon_id"]].rename(columns={"gene_id": "promoter_gene"}),
            on="operon_id")
        hits = hits.merge(op_map, on="promoter_gene", how="left").merge(
            annot[["gene_id", "gene_name", "gene_description"]], on="gene_id", how="left")
        hits.to_csv(out / "motif_genes.csv", index=False)
    disc = pd.DataFrame()
    if not cfg.skip_discovery:
        disc = discover(tgt, bgd, cl, refs=prom.set_index("gene_id").ref_pos)
        if not disc.empty:
            disc.to_csv(out / "denovo_patterns.csv", index=False)

    log(f"  {cl}: {len(tgt)} target / {len(bgd)} background promoters, "
        f"{len(motifs)} motifs, {int((enr.q < 0.05).sum())} enriched (q<0.05)"
        + (f", {len(disc)} de novo patterns" if not disc.empty else ""))
    return enr, hits, disc


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work-dir", default=".")
    for k, v in DEFAULTS.items():
        ap.add_argument(f"--{k.replace('_', '-')}", default=v, type=type(v))
    ap.add_argument("--clusters-only", nargs="*", default=None,
                    help="analyse only these clusters")
    ap.add_argument("--skip-meme", action="store_true")
    ap.add_argument("--skip-discovery", action="store_true",
                    help="skip the built-in k-mer / dyad discovery")
    ap.add_argument("--extra-motifs", nargs="*", default=[],
                    help="extra .meme files to scan with (e.g. a Sigma54 matrix)")
    ap.add_argument("--threads", type=int, default=1)
    cfg = ap.parse_args()

    if not cfg.skip_meme and not have_meme():
        log("MEME suite not found on PATH - running with --skip-meme.\n"
            "Activate the conda environment that has it, or pass --skip-meme.")
        cfg.skip_meme = True

    log("Loading inputs...")
    annot, mean_expr, clusters, genome, pub = load_inputs(cfg)
    log(f"  {len(annot)} annotated genes, {len(clusters)} with a cluster, "
        f"{clusters.cluster.nunique()} clusters, genome {len(genome):,} bp")

    log("Calling operons...")
    operons = call_operons(annot, mean_expr, cfg)
    log(f"  {operons.operon_id.nunique()} operons from {len(operons)} genes")

    log("Building promoters...")
    prom, seqs = build_promoters(operons, genome, pub, cfg)
    counts = np.array([sum(s.count(b) for s in seqs.values()) for b in ALPHA], dtype=float)
    bg = counts / counts.sum()
    log(f"  {len(prom)} promoters; background ACGT = {np.round(bg, 3)}")

    extra = []
    fliA = build_fliA_motif(pub)
    if fliA:
        extra.append(fliA)
    extra.append(motif_from_iupac("TTAAGNNNNNNNNNNNNNNNNCCGATA",
                                  "FliA-consensus", "published"))
    for f in cfg.extra_motifs:
        extra += read_meme_motifs(f, "external")

    cl_list = cfg.clusters_only or sorted(clusters.cluster.unique())
    log(f"Analysing {len(cl_list)} clusters: {', '.join(map(str, cl_list))}")

    args = (prom, seqs, clusters, operons, annot, extra, cfg, bg)
    if cfg.threads > 1 and not cfg.skip_meme:
        with ThreadPoolExecutor(cfg.threads) as ex:
            results = list(ex.map(lambda c: analyse_cluster(c, *args), cl_list))
    else:
        results = [analyse_cluster(c, *args) for c in cl_list]

    enr = pd.concat([r[0] for r in results if r[0] is not None], ignore_index=True)
    hits = pd.concat([r[1] for r in results if r[1] is not None and not r[1].empty],
                     ignore_index=True)
    disc_all = [r[2] for r in results if r[2] is not None and not r[2].empty]
    disc = pd.concat(disc_all, ignore_index=True) if disc_all else pd.DataFrame()
    if not disc.empty:
        disc.to_csv(Path(cfg.work_dir) / cfg.out_dir / "all_clusters_denovo.csv", index=False)
    root = Path(cfg.work_dir) / cfg.out_dir
    enr.to_csv(root / "all_clusters_enrichment.csv", index=False)
    hits.to_csv(root / "all_clusters_motif_genes.csv", index=False)

    write_summary(root, enr, hits, prom, clusters, annot, disc)
    log(f"\nDone. Results in {root}")


def write_summary(root: Path, enr, hits, prom, clusters, annot, disc=None):
    lines = ["# Per-cluster promoter motif analysis", ""]
    lines.append(f"- promoters: {len(prom)} "
                 f"({(prom.window_type == 'published_TSS').sum()} on published TSSs)")
    lines.append(f"- clusters analysed: {enr.cluster.nunique()}")
    lines.append(f"- motifs tested: {len(enr)}; enriched at q<0.05: {(enr.q < 0.05).sum()}")
    lines.append("")

    lines.append("## Strongest enrichment per cluster\n")
    top = (enr[enr.q < 0.05].sort_values("p").groupby("cluster").head(3))
    if top.empty:
        lines.append("_Nothing reached q<0.05._\n")
    else:
        lines.append("| cluster | motif | consensus | target | background | OR | q |")
        lines.append("|---|---|---|---|---|---|---|")
        for _, r in top.iterrows():
            lines.append(f"| {r.cluster} | {r.motif} | `{r.consensus}` | "
                         f"{r.target_hit}/{r.target_n} ({r.target_pct}%) | "
                         f"{r.bg_pct}% | {r.odds} | {r.q:.2g} |")
        lines.append("")

    lines.append("## Published motifs across clusters\n")
    pubm = enr[enr.source == "published"]
    if not pubm.empty:
        lines.append("Published motifs were derived from TSS-anchored promoters, so "
                     "the `indep_` columns repeat the test on start-codon-anchored "
                     "promoters only, where no training data is involved.\n")
        lines.append("| motif | cluster | target % | bg % | OR | p | indep target % | indep bg % | indep OR | indep p |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|")
        for _, r in pubm.sort_values(["motif", "p"]).iterrows():
            lines.append(f"| {r.motif} | {r.cluster} | {r.target_pct} | {r.bg_pct} | "
                         f"{r.odds} | {r.p:.2g} | {r.indep_target_pct} | "
                         f"{r.indep_bg_pct} | {r.indep_odds} | {r.indep_p:.2g} |")
        lines.append("")

    lines.append("## Site positioning\n")
    lines.append("A real promoter element sits at a consistent distance from the "
                 "anchor; a wide IQR suggests chance matches.\n")
    pos = enr[(enr.q < 0.05) & enr.median_pos.notna()].sort_values("pos_iqr").head(15)
    if not pos.empty:
        lines.append("| cluster | motif | median pos | IQR | target % |")
        lines.append("|---|---|---|---|---|")
        for _, r in pos.iterrows():
            lines.append(f"| {r.cluster} | {r.motif} | {r.median_pos:.0f} | "
                         f"{r.pos_iqr:.0f} | {r.target_pct} |")
        lines.append("")

    if disc is not None and not disc.empty:
        lines.append("## De novo enriched patterns (k-mers and spaced dyads)\n")
        lines.append("| cluster | kind | pattern | target % | background % | OR | q | median pos | IQR |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for _, r in disc.sort_values(["cluster", "p"]).groupby("cluster").head(5).iterrows():
            lines.append(f"| {r.cluster} | {r.kind} | `{r.pattern}` | {r.target_pct} | "
                         f"{r.bg_pct} | {r.odds} | {r.q:.2g} | {r.median_pos} | {r.pos_iqr} |")
        lines.append("")

    (root / "SUMMARY.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
