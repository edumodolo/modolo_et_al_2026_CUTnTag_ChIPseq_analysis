#!/usr/bin/env bash
# =============================================================================
# 00b_TIPseq_T7_dedup_cleanup.sh
#
# Run AFTER 00_processing_chip_cnt_atac_data.sh. Finishes the TIP-seq libraries
# the way Bartlett et al. 2021 did: after samtools markdup (done by script 00),
# remove "T7 duplicates", i.e. keep ONE read pair per read-1 start.
#
# Why markdup is not enough for TIP-seq
#   One in-situ T7 insertion is transcribed many times; every transcript is
#   converted back to DNA and gets its second adapter at a different place.
#   The copies therefore share read 1 (the insertion site) but have different
#   read-2 ends. markdup needs BOTH ends to match, so it keeps them all.
#   Example: insertion at chr7:27,100,000 (+) -> pairs ending at 27,100,180,
#   27,100,410 and 27,100,095. markdup keeps 3; T7 deduplication keeps 1.
#
# What this script does, for every sample_name in TIP_SAMPLES
#   1. reads  alignment/bam/final/<sample_name>.clean.final.bam   (script 00 output,
#      already markdup-deduplicated, chr1-22/X/Y, blacklist removed)
#      and writes alignment/bam/final/<sample_name>.clean.final.rmT7dup.bam (+ .bai)
#      keeping one pair per T7 key:
#        T7_KEY_MODE=5prime  (default) chromosome + read-1 5' end + strand, i.e. the
#                             insertion site (aligned coordinates, like Bartlett's BED)
#        T7_KEY_MODE=bartlett chromosome + leftmost coordinate of read 1, no strand
#                             (literal re-implementation of removeT7dups.R)
#      Only complete pairs are used: script 00 removes blacklisted reads one at a
#      time, so a few reads lose their mate; those unpaired reads are dropped and
#      counted (unpaired_reads_dropped in the log). One pair is kept per key; which
#      copy is kept is arbitrary (first in read-name order), as in removeT7dups.R.
#      Also writes summary/logs/<sample_name>_rmT7dup.log and
#      summary/logs/<sample_name>_T7_copies_per_insertion.tsv (how many pairs
#      shared each insertion; the linear-amplification analogue of PCR copies).
#   2. bigWig alignment/bigwig/<sample_name>_rmT7dup_raw.bw with the SAME bamCoverage
#      settings as script 00 (paired-end: --extendReads, --binSize 1), .md5, and a
#      copy in WEB_DIR_MASTER.
#   3. HOMER tag directory homer_qc/<sample_name>_rmT7dup_tagdir (same options as
#      script 00) if makeTagDirectory is on PATH; otherwise that column is set to NA.
#   4. summary/Master_Sample_Metrics.tsv: the TIP-seq row now points to the new
#      BAM / bigWig / tag dir, with updated final_mapped_fragments, md5 and UCSC
#      track text; new columns t7_duplicate_count and t7_duplicate_rate (NA for
#      every other library). The original table is kept as
#      Master_Sample_Metrics.before_T7dedup.tsv; summary/UCSC_tracks.txt likewise.
#      Optional relabelling (NEW_TIP_LABELS / NEW_TIP_ASSAY) so downstream regexes
#      such as '^CnT_' no longer pick up the TIP-seq library.
#
# Nothing is deleted: the markdup-only BAM and bigWig stay where they were.
# NOTE: re-running script 00 regenerates Master_Sample_Metrics.tsv from scratch
#       and drops these edits; just re-run this script afterwards (it skips work
#       already done).
#
# Environment: chrom_prof_processing_v2 (samtools, pysam, pandas, deeptools)
# Usage:       bash 00b_TIPseq_T7_dedup_cleanup.sh
# =============================================================================
set -euo pipefail

# ─── CONFIG ───────────────────────────────────────────────────────────────────
BASE_DIR="${BASE_DIR:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16}"
WEB_DIR_MASTER="${WEB_DIR_MASTER:-/homer_data/www/html/emodolo/modolo_et_al_2026/CnTvsTIP-seq_11-16}"
WEB_URL_MASTER="${WEB_URL_MASTER:-http://homer.ucsd.edu/emodolo/modolo_et_al_2026/CnTvsTIP-seq_11-16}"
GENOME="${GENOME:-hg38}"
THREADS="${THREADS:-16}"
BIGWIG_BIN_SIZE="${BIGWIG_BIN_SIZE:-1}"          # script 00 default
# sample_name(s) of the TIP-seq libraries (column 2 of rename_files_plot_labels.tab), space-separated
TIP_SAMPLES="${TIP_SAMPLES:-CnT_H3K27me3_SRR16963159_HCT116_ID512_TIP1}"
T7_KEY_MODE="${T7_KEY_MODE:-5prime}"            # 5prime | bartlett
# Optional relabelling of the TIP-seq row(s), same order as TIP_SAMPLES ("" = keep).
NEW_TIP_LABELS="${NEW_TIP_LABELS-TIP_H3K27me3_HCT116_Bartlett_2021_rep1}"
NEW_TIP_ASSAY="${NEW_TIP_ASSAY-TIP}"
TIP_COLOR="${TIP_COLOR:-29,120,116}"            # UCSC colour for TIP-seq (teal); CUT&Tag stays red

# ─── PATHS (script 00 layout) ─────────────────────────────────────────────────
FINAL_BAM_DIR="${BASE_DIR}/alignment/bam/final"
BIGWIG_DIR="${BASE_DIR}/alignment/bigwig"
HOMER_QC_DIR="${BASE_DIR}/homer_qc"
SUMMARY_DIR="${BASE_DIR}/summary"
LOG_DIR="${SUMMARY_DIR}/logs"
MASTER="${SUMMARY_DIR}/Master_Sample_Metrics.tsv"
UCSC_TRACKS="${SUMMARY_DIR}/UCSC_tracks.txt"

echo "════════════════════════════════════════════════════════════"
echo " 00b  TIP-seq T7 duplicate removal + master table update"
echo "   BASE_DIR: ${BASE_DIR}"
echo "   samples : ${TIP_SAMPLES}   (key: ${T7_KEY_MODE})"
echo "════════════════════════════════════════════════════════════"
for t in samtools bamCoverage python md5sum; do
  command -v "$t" >/dev/null || { echo "ERROR: $t not found (conda activate chrom_prof_processing_v2)" >&2; exit 1; }
done
python -c "import pysam, pandas" 2>/dev/null || { echo "ERROR: need pysam + pandas" >&2; exit 1; }
[[ -s "$MASTER" ]] || { echo "ERROR: master table not found: $MASTER" >&2; exit 1; }
[[ "$T7_KEY_MODE" == "5prime" || "$T7_KEY_MODE" == "bartlett" ]] || { echo "ERROR: T7_KEY_MODE must be 5prime or bartlett" >&2; exit 1; }
mkdir -p "$LOG_DIR" "$WEB_DIR_MASTER" 2>/dev/null || true

# ─── 1. T7 DEDUPLICATION (pysam, two passes, keeps both mates of the kept pair) ─
T7PY="${SUMMARY_DIR}/.rmT7dup.py"
cat > "$T7PY" <<'PYEOF'
# Input: the final BAM sorted BY READ NAME, so both mates of a pair are adjacent.
# Only complete pairs (exactly one primary read 1 + one primary read 2) are
# considered: script 00 removes blacklisted reads one by one (bedtools intersect
# -v -abam), which can leave a read whose mate was removed; such unpaired reads
# are dropped and counted. Among complete pairs, one is kept per T7 key (the
# first in read-name order; which copy is kept is arbitrary, as in removeT7dups.R).
import sys, collections, pysam
inbam, outbam, logf, famf, mode = sys.argv[1:6]
def key(r):
    if mode == "bartlett":                      # chrom + leftmost coordinate of read 1, no strand
        return (r.reference_id, r.reference_start)
    if r.is_reverse:                            # read-1 5' end = insertion site, strand-aware
        return (r.reference_id, r.reference_end - 1, 1)
    return (r.reference_id, r.reference_start, 0)
fam = {}
n_pairs = n_keep = n_unpaired_reads = n_written = 0
def flush(grp, out):
    global n_pairs, n_keep, n_unpaired_reads, n_written
    prim = [r for r in grp if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
    r1 = [r for r in prim if r.is_read1]; r2 = [r for r in prim if r.is_read2]
    if len(r1) != 1 or len(r2) != 1:
        n_unpaired_reads += len(prim); return
    n_pairs += 1
    k = key(r1[0]); c = fam.get(k, 0) + 1; fam[k] = c
    if c == 1:
        n_keep += 1
        for r in grp: out.write(r); n_written += 1
with pysam.AlignmentFile(inbam) as bam, pysam.AlignmentFile(outbam, "wb", template=bam) as out:
    grp, name = [], None
    for r in bam.fetch(until_eof=True):
        if r.query_name != name and grp:
            flush(grp, out); grp = []
        name = r.query_name; grp.append(r)
    if grp: flush(grp, out)
hist = collections.Counter(fam.values())
with open(famf, "w") as f:
    f.write("pairs_per_insertion\tn_insertions\n")
    for c in sorted(hist): f.write(f"{c}\t{hist[c]}\n")
with open(logf, "w") as f:
    f.write(f"input_bam\t{inbam}\noutput_bam\t{outbam}\nkey_mode\t{mode}\npairing\tcomplete_pairs_only\n")
    f.write(f"pairs_in\t{n_pairs}\npairs_kept\t{n_keep}\nT7_duplicate_pairs\t{n_pairs - n_keep}\n")
    f.write(f"T7_duplicate_rate\t{(n_pairs - n_keep) / max(n_pairs, 1):.4f}\n")
    f.write(f"mean_pairs_per_insertion\t{n_pairs / max(n_keep, 1):.4f}\nreads_written\t{n_written}\n")
    f.write(f"unpaired_reads_dropped\t{n_unpaired_reads}\n")
print(f"    complete pairs {n_pairs:,}  kept {n_keep:,}  T7 duplicate rate {(n_pairs - n_keep) / max(n_pairs, 1):.3f}  "
      f"mean pairs per insertion {n_pairs / max(n_keep, 1):.3f}  unpaired reads dropped {n_unpaired_reads:,}")
PYEOF

for sb in $TIP_SAMPLES; do
  inbam="${FINAL_BAM_DIR}/${sb}.clean.final.bam"
  outbam="${FINAL_BAM_DIR}/${sb}.clean.final.rmT7dup.bam"
  t7log="${LOG_DIR}/${sb}_rmT7dup.log"
  echo "🧬 ${sb}"
  samtools quickcheck "$inbam" 2>/dev/null || { echo "ERROR: missing/invalid final BAM: $inbam" >&2; exit 1; }
  if [[ -s "$outbam" && -s "${outbam}.bai" && -s "$t7log" ]] && grep -qx "key_mode"$'\t'"${T7_KEY_MODE}" "$t7log" \
     && grep -qx "pairing"$'\t'"complete_pairs_only" "$t7log"; then
    echo "  ⏩ T7-deduplicated BAM exists"
  else
    echo "  → removing T7 duplicates (complete pairs only)"
    rm -f "$outbam" "${outbam}.bai"
    TMPD="${FINAL_BAM_DIR}/.rmT7dup_tmp_${sb}"; mkdir -p "$TMPD"
    samtools sort -n -@ "$THREADS" -T "$TMPD/ns" -o "$TMPD/namesorted.bam" "$inbam"      # mates adjacent
    python "$T7PY" "$TMPD/namesorted.bam" "$TMPD/kept_unsorted.bam" "$t7log" "${LOG_DIR}/${sb}_T7_copies_per_insertion.tsv" "$T7_KEY_MODE"
    samtools sort -@ "$THREADS" -T "$TMPD/cs" -o "${outbam}.tmp.bam" "$TMPD/kept_unsorted.bam"   # back to coordinate order
    mv "${outbam}.tmp.bam" "$outbam"
    samtools index -@ "$THREADS" "$outbam"
    rm -rf -- "$TMPD"
  fi
  # sanity: every kept read must still have its mate
  n_r1=$(samtools view -c -f 64 "$outbam"); n_r2=$(samtools view -c -f 128 "$outbam")
  [[ "$n_r1" == "$n_r2" ]] || { echo "ERROR: read1/read2 counts differ in $outbam ($n_r1 vs $n_r2)" >&2; exit 1; }

  # ─── 2. BIGWIG (script 00 settings for paired-end libraries) ───────────────
  bw="${BIGWIG_DIR}/${sb}_rmT7dup_raw.bw"
  if [[ -s "$bw" && -s "${bw}.md5" && "$bw" -nt "$outbam" ]]; then
    echo "  ⏩ bigWig exists"
  else
    echo "  → bigWig"
    bamCoverage -b "$outbam" --binSize "$BIGWIG_BIN_SIZE" -p "$THREADS" -o "$bw" --extendReads
    md5sum "$bw" | awk '{print $1}' > "${bw}.md5"
  fi
  cp -f "$bw" "$WEB_DIR_MASTER/" 2>/dev/null || echo "  ⚠ could not copy bigWig to $WEB_DIR_MASTER"

  # ─── 3. HOMER tag directory (optional; same options as script 00) ──────────
  tag_dir="${HOMER_QC_DIR}/${sb}_rmT7dup_tagdir"
  if command -v makeTagDirectory >/dev/null; then
    if [[ ! -d "$tag_dir" ]]; then
      echo "  → HOMER tag directory"
      mkdir -p "$HOMER_QC_DIR"
      makeTagDirectory "$tag_dir" "$outbam" -genome "$GENOME" -checkGC -fragLength 200 \
          > "${LOG_DIR}/${sb}_rmT7dup_makeTagDir.log" 2>&1 || { echo "  ⚠ makeTagDirectory failed (see log)"; rm -rf "$tag_dir"; }
    fi
  else
    echo "  ⚠ makeTagDirectory not on PATH: location_homer_tagdir set to NA for this library"
  fi
done

# ─── 4. MASTER TABLE + UCSC TRACK FILE ────────────────────────────────────────
# The backup is (re)taken whenever the current table does not carry this script's
# edits yet, i.e. on the first run and after any re-run of script 00. Edits are
# always applied to that backup, so running this script twice gives the same table.
if ! head -1 "$MASTER" | tr '\t' '\n' | grep -qx "t7_duplicate_count"; then
  cp -p "$MASTER" "${SUMMARY_DIR}/Master_Sample_Metrics.before_T7dedup.tsv"
fi
if [[ -s "$UCSC_TRACKS" ]] && ! grep -q "markdup + T7 dedup" "$UCSC_TRACKS"; then
  cp -p "$UCSC_TRACKS" "${SUMMARY_DIR}/UCSC_tracks.before_T7dedup.txt"
fi

export MASTER UCSC_TRACKS SUMMARY_DIR FINAL_BAM_DIR BIGWIG_DIR HOMER_QC_DIR LOG_DIR WEB_URL_MASTER TIP_SAMPLES NEW_TIP_LABELS NEW_TIP_ASSAY TIP_COLOR
python - <<'PYEOF'
import os, pandas as pd
E = os.environ
src = os.path.join(E["SUMMARY_DIR"], "Master_Sample_Metrics.before_T7dedup.tsv")   # always edit from the pristine copy
m = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
samples = E["TIP_SAMPLES"].split()
labels = E.get("NEW_TIP_LABELS", "").split()
if "t7_duplicate_count" not in m: m["t7_duplicate_count"] = "NA"
if "t7_duplicate_rate" not in m: m["t7_duplicate_rate"] = "NA"
ucsc_old_new = {}
for i, sb in enumerate(samples):
    hit = m.sample_name == sb
    if hit.sum() != 1:
        raise SystemExit(f"ERROR: sample_name {sb} found {int(hit.sum())} times in {src}")
    log = dict(l.rstrip("\n").split("\t", 1) for l in open(os.path.join(E["LOG_DIR"], f"{sb}_rmT7dup.log")))
    bam = os.path.join(E["FINAL_BAM_DIR"], f"{sb}.clean.final.rmT7dup.bam")
    bw = os.path.join(E["BIGWIG_DIR"], f"{sb}_rmT7dup_raw.bw")
    tag = os.path.join(E["HOMER_QC_DIR"], f"{sb}_rmT7dup_tagdir")
    md5 = open(bw + ".md5").read().strip() if os.path.exists(bw + ".md5") else "NA"
    old_ucsc = m.loc[hit, "ucsc_genome_browser_track_text"].iloc[0]
    if i < len(labels) and labels[i]: m.loc[hit, "plot_label"] = labels[i]
    if E.get("NEW_TIP_ASSAY", ""): m.loc[hit, "assay"] = E["NEW_TIP_ASSAY"]
    lab = m.loc[hit, "plot_label"].iloc[0]
    name = f"{lab} Raw"
    ucsc = (f'track type=bigWig name="{name}" description="{name} (markdup + T7 dedup)" '
            f'bigDataUrl={E["WEB_URL_MASTER"]}/{os.path.basename(bw)} color={E["TIP_COLOR"]} visibility=full yLineOnOff=on '
            f'autoScale=on alwaysZero=on graphType=bar maxHeightPixels=128:75:11 windowingFunction=maximum smoothingWindow=off')
    m.loc[hit, "final_mapped_fragments"] = log["pairs_kept"]
    m.loc[hit, "t7_duplicate_count"] = log["T7_duplicate_pairs"]
    m.loc[hit, "t7_duplicate_rate"] = log["T7_duplicate_rate"]
    m.loc[hit, "location_final_bam"] = bam
    m.loc[hit, "location_final_bigwig"] = bw
    m.loc[hit, "location_homer_tagdir"] = tag if os.path.isdir(tag) else "NA"
    m.loc[hit, "bigwig_md5sum"] = md5
    m.loc[hit, "ucsc_genome_browser_track_text"] = ucsc
    ucsc_old_new[old_ucsc] = ucsc
    print(f"  ✓ master row {sb}: plot_label={lab}, final_mapped_fragments={log['pairs_kept']}, T7 dup rate={log['T7_duplicate_rate']}")
with open(E["MASTER"] + ".tmp", "w") as fo:          # plain TSV: no CSV quoting (pandas would wrap the UCSC text in quotes)
    fo.write("\t".join(m.columns) + "\n")
    for row in m.itertuples(index=False):
        fo.write("\t".join("" if v is None else str(v) for v in row) + "\n")
os.replace(E["MASTER"] + ".tmp", E["MASTER"])
# UCSC track file: swap the TIP-seq line(s)
usrc = os.path.join(E["SUMMARY_DIR"], "UCSC_tracks.before_T7dedup.txt")
if os.path.exists(usrc):
    lines = open(usrc).read().splitlines()
    lines = [ucsc_old_new.get(l, l) for l in lines]
    open(E["UCSC_TRACKS"], "w").write("\n".join(lines) + "\n")
# every location in the table must exist
bad = []
for col in ("location_final_bam", "location_final_bigwig"):
    for lab, p in zip(m.plot_label, m[col]):
        if p not in ("", "NA") and not os.path.exists(p): bad.append(f"{lab}: {col} -> {p}")
print("  ✓ all final BAM / bigWig paths in the master table exist" if not bad else "  ⚠ missing files:\n    " + "\n    ".join(bad))
PYEOF

echo ""
echo "Done. Updated: ${MASTER}"
echo "      Backup : ${SUMMARY_DIR}/Master_Sample_Metrics.before_T7dedup.tsv"
echo "      UCSC   : ${UCSC_TRACKS}"
for sb in $TIP_SAMPLES; do echo "      Log    : ${LOG_DIR}/${sb}_rmT7dup.log"; done
