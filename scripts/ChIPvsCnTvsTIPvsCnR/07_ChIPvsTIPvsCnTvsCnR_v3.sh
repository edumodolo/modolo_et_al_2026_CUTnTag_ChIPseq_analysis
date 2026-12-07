#!/usr/bin/env bash
# =============================================================================
# 07_ChIPvsTIPvsCnTvsCnR.sh
#
# HCT116 H3K27me3 profiled by four methods: ChIP-seq, CUT&Tag, CUT&RUN and
# TIP-seq. One self-contained script for the final manuscript figure.
#
#   Panel A  Horizontal GC-sorted heatmaps with binned average-signal lines
#            (matrix from deepTools computeMatrix reference-point; drawn in R
#            with ggplot2 + patchwork, because plotHeatmap cannot draw it).
#            Two rows: all Polycomb-repressed 3 kb bins (top) and all active
#            gene-body 3 kb bins (bottom, background reference); one column per
#            dataset, left to right GC content, CUT&Tag, TIP-seq, ChIP-seq,
#            CUT&RUN, DNase-seq (HM_TRACK_ORDER). In each row the
#            bins are ordered by GC content from high (left) to low (right;
#            HM_GC_ORDER). Each cell has a line of the binned average signal
#            (mean over the whole 3 kb bin, averaged over consecutive groups of
#            BPP GC-ranked bins) above a heatmap strip (bin centre +/-1.5 kb,
#            25 bp; each heatmap column = average of K consecutive GC-ranked
#            bins). Within a track the Polycomb and gene-body lines share one y
#            axis; every track has its own y axis and colour scale (signal 0 to
#            its 97th percentile, top 3% capped; GC in magma between its 3rd
#            and 97th percentiles), since libraries are not normalised to each
#            other. Drawn at final print size (default 18 x 7 cm, the top
#            quarter of an A4 page). K, BPP and all other numbers are written
#            to tables/A_heatmap_summary.txt. DEEPTOOLS_HEATMAP=1 also draws the
#            previous vertical deepTools plotHeatmap version.
#   Panel B  log2(A / B) of RAW fragment counts versus bin GC content, one line
#            per quintile of HCT116 EZH2 ChIP-seq fold change (ENCODE
#            ENCFF094GQI), for CUT&Tag/ChIP-seq, TIP-seq/ChIP-seq,
#            CUT&RUN/ChIP-seq and CUT&Tag/TIP-seq (PAIRS). No background
#            subtraction, no scaling and no pseudocount. Each point is
#            log2(sum of A fragments / sum of B fragments) over the Polycomb
#            bins in one EZH2 quintile x 2% GC cell (cells with >= MIN_N_POINT
#            bins). Library depth only shifts a line up or down, so the y
#            values are arbitrary; the slope against GC is what is compared.
#            Every panel spans the same number of log2 units so slopes can be
#            compared by eye. The last panel shows the GC slope per quintile
#            (weighted fit over the plotted points) with a bootstrap 95% CI
#            (bins resampled within quintile).
#   Panel C  Genome browser. Polycomb domains are scanned for windows of
#            WIN_BINS consecutive 3 kb bins with ChIP-seq signal and a wide GC
#            range, ranked by GC range x Spearman(GC, log2 CUT&Tag/ChIP-seq and
#            CUT&Tag/TIP-seq). Writes only a ranked coordinate table
#            (tables/C_browser_candidate_loci.tsv); the browser figure itself
#            is made by hand in the UCSC Genome Browser.
#   figure_captions.md  captions with the numbers from this run filled in.
#
# Regions: script 01 (differential_analysis/01_select_regions_and_differential_anaysis.sh)
#   logic applied to the HCT116 ChromHMM 18-state annotation (ENCFF513PJK).
#   Polycomb-repressed = ReprPC/ReprPCWk domains (TssBiv/EnhBiv kept only when
#   they touch a ReprPC/ReprPCWk domain) tiled into 3 kb bins. Active gene body =
#   genes with >= 20% Tx/TxWk body and an active ChromHMM TSS state at TSS +/-1 kb,
#   tiled into 3 kb bins with active TSS +/-3 kb removed. Blacklist removed.
# Counting: fragments per Polycomb bin from the final BAMs (multiBamSummary,
#   as in script 01: paired-end --extendReads --samFlagInclude 64; single-end
#   --extendReads 200). BAM and read type for each library are taken from the
#   master table row whose location_final_bigwig matches the bigWig given below
#   (fallback: the row whose BAM path contains the same SRR accession).
#
# Environment: four_method_comparison (scripts/env_specs/four_method_comparison.yml:
#              bedtools, deepTools, R: data.table ggplot2 patchwork scales jsonlite);
#              chrom_diff_figures also has everything needed.
# Usage:   conda activate four_method_comparison; bash 07_ChIPvsTIPvsCnTvsCnR.sh
#   Re-runs reuse regions, counts and the heatmap matrix unless an input changed
#   (each file has a <file>.signature recording input paths with size and mtime
#   plus the settings). FORCE=1 rebuilds everything; PLOT_ONLY=1 reuses whatever
#   exists without checking.
# =============================================================================
set -euo pipefail
export LC_ALL=C

# ─── CONFIG ───────────────────────────────────────────────────────────────────
BASE="${BASE:-$HOME/gpfs/2026_modolo_et_al}"
export OUT_DIR="${OUT_DIR:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/ChIPvsCnTvsTIPvsCnR_HCT116_v2}"

# Libraries. bigWigs are the raw (unnormalised) per-library tracks used in the heatmap.
BW_CHIP="${BW_CHIP:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16/alignment/bigwig/chip_H3K27me3_SRR4235762_HCT116_ID755_BER1_raw.bw}"
BW_CNT="${BW_CNT:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16/alignment/bigwig/CnT_H3K27me3_SRR16963158_HCT116_ID512_CNT1_raw.bw}"
BW_TIP="${BW_TIP:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16/alignment/bigwig/CnT_H3K27me3_SRR16963159_HCT116_ID512_TIP1_rmT7dup_raw.bw}"
BW_CNR="${BW_CNR:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/CUTnRUN_HCT116_analysis/output_full_11-25/alignment/bigwig/CnR_H3K27me3_SRR34306251_HCT116_ID505_NEI1_raw.bw}"
# Master sample tables (final BAM and read type per library)
MASTER_HCT="${MASTER_HCT:-$HOME/gpfs/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16/summary/Master_Sample_Metrics.tsv}"   # ChIP-seq, CUT&Tag, TIP-seq
MASTER_CNR="${MASTER_CNR:-$HOME/gpfs/2026_modolo_et_al/CUTnRUN_HCT116_analysis/output_full_11-25/summary/Master_Sample_Metrics.tsv}"          # CUT&RUN

# Reference data
CHROMHMM_BED="${CHROMHMM_BED:-${BASE}/reference_datasets/chromHMM_annotations/output/HCT116_hg38_ChromHMM_18state_ENCFF513PJK.bed}"
GENE_BODIES="${GENE_BODIES:-${BASE}/reference_datasets/hg38_genomic_annotations/gene_body/canonical_geneBodies.hg38.bed}"
BLACKLIST="${BLACKLIST:-$HOME/gpfs/genomes/bedfiles/hg38-blacklist.v2.bed}"
export CHROM_SIZES="${CHROM_SIZES:-$HOME/gpfs/Homer/data/genomes/hg38/chrom.sizes}"
GC_BW="${GC_BW:-${BASE}/reference_datasets/GC_content/output/bigwigs/hg38_gc5Base.bw}"
DNASE_BW="${DNASE_BW:-${BASE}/reference_datasets/DNase-seq/output/bigwigs/DNase_HCT116_ENCFF110HOX.bigWig}"
EZH2_BW="${EZH2_BW:-${BASE}/reference_datasets/EZH2_ChIP-seq/output/bigwigs/EZH2_HCT116_ENCFF094GQI_FC.bigWig}"

# Region geometry (= script 01)
BIN_SIZE=3000; TSS_PROMOTER_WINDOW=1000; MIN_BODY_TX_FRAC=0.20; TSS_EXCLUDE_WINDOW=3000

# Panel A: heatmap (colour conventions of 05_heatmap_violinplot_quantifications.sh)
HM_FLANK="${HM_FLANK:-1500}"; HM_BINSIZE="${HM_BINSIZE:-25}"
export HEATMAP_COLOR_CAP_FRACTION="${HEATMAP_COLOR_CAP_FRACTION:-0.03}"   # top 3% of each column capped (and GC's bottom 3%)
GC_COLORS="${GC_COLORS:-#000004,#51127c,#b73779,#fc8961,#fcfdbf}"        # magma (05)
DNASE_COLORS="${DNASE_COLORS:-white,#02C49B}"; MARK_COLORS="${MARK_COLORS:-white,green}"
export GC_ZMIN="${GC_ZMIN:-}" GC_ZMAX="${GC_ZMAX:-}"   # empty = 3rd-97th percentile of the GC column (05 rule); set both for fixed limits
export N_GB_HEATMAP="${N_GB_HEATMAP:-0}"   # 0 = all active gene-body bins; N = random N (seed 42)
# Panel A layout (horizontal heatmaps + average-signal lines, drawn in R)
export HM_GC_ORDER="${HM_GC_ORDER:-descending}"      # descending = GC-rich bins on the left (high -> low); ascending = GC-poor on the left
export HM_MAX_COLUMNS="${HM_MAX_COLUMNS:-2000}"      # max heatmap pixel columns over both groups; K = ceiling(total bins / this) consecutive GC-ranked bins averaged per column
export LINE_N_POINTS="${LINE_N_POINTS:-100}"         # points on the Polycomb line; BPP = ceiling(n_Polycomb / this) bins averaged per point (gene-body line uses the same BPP)
export LINE_Y_FROM_ZERO="${LINE_Y_FROM_ZERO:-1}"     # 1 = signal line axes start at 0 (the GC axis always fits its data)
export HM_TRACK_ORDER="${HM_TRACK_ORDER:-GC,CnT,TIP,ChIP,CnR,DNase}"   # dataset columns, left to right; keys GC DNase ChIP CnT CnR TIP (any subset/order)
export LINE_COLORS="${LINE_COLORS:-#51127c,#02C49B,#3936ff,#ff3b3b,#E08A00,#1D7874}"   # GC, DNase, ChIP, CUT&Tag, CUT&RUN, TIP (panel B colours)
export HM_FIG_WIDTH_CM="${HM_FIG_WIDTH_CM:-18}" HM_FIG_HEIGHT_CM="${HM_FIG_HEIGHT_CM:-7}"   # final print size; A4 = 21 x 29.7 cm, top quarter = 21 x 7.4 cm
export HM_FONT_PT="${HM_FONT_PT:-6}"                 # title size (pt); axis text is 1 pt smaller
DEEPTOOLS_HEATMAP="${DEEPTOOLS_HEATMAP:-0}"          # 1 = also draw the previous vertical deepTools plotHeatmap figure
HEATMAP_HEIGHT_CM="${HEATMAP_HEIGHT_CM:-16}"; HEATMAP_WIDTH_CM="${HEATMAP_WIDTH_CM:-4}"   # deepTools figure only

# Panel B: raw ratio vs GC within EZH2 quintiles
export PAIRS="${PAIRS:-cnt:chip tip:chip cnr:chip cnt:tip}"   # A:B -> log2(A/B); add cnt:cnr or cnr:tip if wanted
export GC_STEP="${GC_STEP:-2}" MIN_N_POINT="${MIN_N_POINT:-30}" N_BOOT="${N_BOOT:-200}"
export GC_PLOT_LO="${GC_PLOT_LO:-}" GC_PLOT_HI="${GC_PLOT_HI:-}"   # optional GC limits (%) for the plotted points

# Panel C: ranked genome-browser loci (table only; the browser figure is made by hand)
export WIN_BINS="${WIN_BINS:-10}"                   # window = WIN_BINS consecutive Polycomb 3 kb bins (30 kb)
export MIN_GC_RANGE="${MIN_GC_RANGE:-12}"           # max - min bin GC within the window (percentage points)
export CHIP_MIN_QUANTILE="${CHIP_MIN_QUANTILE:-0.5}"   # window median ChIP-seq >= this quantile of all Polycomb bins
export N_CANDIDATES="${N_CANDIDATES:-50}" UCSC_PAD="${UCSC_PAD:-15000}"   # rows in the table; flank added to ucsc_position

THREADS="${THREADS:-16}"; FORCE="${FORCE:-0}"; PLOT_ONLY="${PLOT_ONLY:-0}"

REG="${OUT_DIR}/regions"; export DAT="${OUT_DIR}/data"; export FIG="${OUT_DIR}/figures"; export TAB="${OUT_DIR}/tables"
SCR="${OUT_DIR}/scripts"; TMP="${OUT_DIR}/_tmp"
if [[ "$FORCE" == "1" ]]; then rm -rf -- "$REG" "$DAT"; fi
mkdir -p "$REG" "$DAT" "$FIG" "$TAB" "$SCR" "$TMP"

echo "════════════════════════════════════════════════════════════"
echo " 07  HCT116 H3K27me3: ChIP-seq / CUT&Tag / CUT&RUN / TIP-seq  ->  ${OUT_DIR}"
echo "════════════════════════════════════════════════════════════"
TOOLS=(bedtools multiBamSummary multiBigwigSummary computeMatrix Rscript awk)
if [[ "$DEEPTOOLS_HEATMAP" == "1" ]]; then TOOLS+=(plotHeatmap); fi
for t in "${TOOLS[@]}"; do
  command -v "$t" >/dev/null || { echo "ERROR: missing tool $t (conda activate four_method_comparison)" >&2; exit 1; }
done
Rscript -e 'for (p in c("data.table", "ggplot2", "patchwork", "scales", "jsonlite")) if (!requireNamespace(p, quietly = TRUE)) { cat("ERROR: missing R package", p, "\n"); quit(status = 1) }' >&2 \
  || exit 1
for f in "$MASTER_HCT" "$MASTER_CNR" "$CHROMHMM_BED" "$GENE_BODIES" "$BLACKLIST" "$CHROM_SIZES" "$GC_BW" "$DNASE_BW" "$EZH2_BW" \
         "$BW_CHIP" "$BW_CNT" "$BW_TIP" "$BW_CNR"; do
  [[ -s "$f" ]] || { echo "ERROR: missing file $f" >&2; exit 1; }
done

# ─── master-table lookups ─────────────────────────────────────────────────────
# Row = the one whose location_final_bigwig has the same file name as the bigWig
# used in the heatmap; fallback = first row whose location_final_bam contains the
# bigWig's SRR accession. CSV quoting in cells (written by older 00b runs) is stripped.
master_field() {   # master, bigwig, column name -> value
  local srr; srr=$(basename "$2" | grep -oE 'SRR[0-9]+' | head -n 1 || true)
  awk -F'\t' -v bw="$(basename "$2")" -v srr="$srr" -v want="$3" '
    function cl(x) { gsub(/\r/, "", x); gsub(/^"|"$/, "", x); return x }
    NR == 1 { for (i = 1; i <= NF; i++) { h = cl($i); if (h == "location_final_bigwig") cb = i; if (h == "location_final_bam") cm = i; if (h == want) cw = i }; next }
    cw == "" { exit }
    { n = split(cl($cb), p, "/"); if (p[n] == bw) { hit = cl($cw); found = 1; exit }
      if (alt == "" && srr != "" && index(cl($cm), srr) > 0) alt = cl($cw) }
    END { if (found) print hit; else if (alt != "") print alt }' "$1"
}

METHODS=(chip cnt cnr tip)                       # internal keys, in heatmap column order
METHOD_NAMES=("ChIP-seq" "CUT&Tag" "CUT&RUN" "TIP-seq")
METHOD_BW=("$BW_CHIP" "$BW_CNT" "$BW_CNR" "$BW_TIP")
METHOD_MASTER=("$MASTER_HCT" "$MASTER_HCT" "$MASTER_CNR" "$MASTER_HCT")
METHOD_BAM=(); METHOD_ENDS=(); METHOD_LABEL=()
for i in "${!METHODS[@]}"; do
  bam=$(master_field "${METHOD_MASTER[$i]}" "${METHOD_BW[$i]}" location_final_bam)
  ends=$(master_field "${METHOD_MASTER[$i]}" "${METHOD_BW[$i]}" read_ends)
  lab=$(master_field "${METHOD_MASTER[$i]}" "${METHOD_BW[$i]}" plot_label)
  if [[ -z "$bam" || ! -s "$bam" ]]; then
    echo "ERROR: no BAM found for $(basename "${METHOD_BW[$i]}") in ${METHOD_MASTER[$i]} (got '${bam}')" >&2; exit 1
  fi
  [[ "$ends" == "Paired" || "$ends" == "Single" ]] || { echo "ERROR: read_ends '${ends}' for ${lab} (expected Paired/Single)" >&2; exit 1; }
  METHOD_BAM+=("$bam"); METHOD_ENDS+=("$ends"); METHOD_LABEL+=("$lab")
  printf '  %-9s %-45s %s (%s)\n' "${METHOD_NAMES[$i]}" "$lab" "$(basename "$bam")" "$ends"
done
case "${METHOD_BAM[3]}" in *rmT7dup*) ;; *) echo "  WARNING: TIP-seq BAM is not the T7-deduplicated file: ${METHOD_BAM[3]}" >&2 ;; esac

# ─── cache helpers ────────────────────────────────────────────────────────────
file_sig() { local x; for x in "$@"; do printf '%s\t%s\n' "$x" "$(stat -c '%s %Y' "$x" 2>/dev/null || stat -f '%z %m' "$x")"; done; }
cache_ok() {   # target, signature text
  if [[ "$PLOT_ONLY" == "1" && -s "$1" ]]; then echo "  reusing $(basename "$1") (PLOT_ONLY=1)"; return 0; fi
  if [[ -s "$1" && -s "$1.signature" && "$(cat "$1.signature")" == "$2" ]]; then echo "  cached: $(basename "$1")"; return 0; fi
  if [[ -s "$1" ]]; then echo "  inputs changed since $(basename "$1") was built -- rebuilding"; fi
  rm -f "$1.signature"; return 1
}

# ─── PART 1: REGION SETS (script 01 logic, HCT116) ────────────────────────────
mainchr() { awk -F'\t' '$1 ~ /^chr([0-9]+|[XY])$/' "$@"; }
dedupe()  { awk -F'\t' '!seen[$1"\t"$2"\t"$3]++'; }
get_states() { awk -F'\t' -v st="$2" 'BEGIN{n=split(st,a," "); for(i=1;i<=n;i++) s[a[i]]=1} ($4 in s){print $1"\t"$2"\t"$3}' "$1" \
                 | mainchr | sort -k1,1 -k2,2n | bedtools merge -i -; }
tile_regions() { bedtools makewindows -b "$1" -w "$2" -i srcwinnum | awk -F'\t' -v w="$2" 'BEGIN{OFS="\t"} ($3-$2)==w' \
                   | sort -k1,1 -k2,2n | bedtools intersect -a - -b "$3" -v | dedupe > "$4"; }
export PC_BED="$REG/HCT116_polycomb_bins.bed"; export GB_BED="$REG/HCT116_genebody_bins.bed"
SIG_REG=$(printf 'regions bin=%s tssWin=%s txFrac=%s tssExcl=%s\n' "$BIN_SIZE" "$TSS_PROMOTER_WINDOW" "$MIN_BODY_TX_FRAC" "$TSS_EXCLUDE_WINDOW"; file_sig "$CHROMHMM_BED" "$GENE_BODIES" "$BLACKLIST")
if ! cache_ok "$PC_BED" "$SIG_REG" || [[ ! -s "$GB_BED" ]]; then
  echo "--- Region sets (ChromHMM $(basename "$CHROMHMM_BED")) ---"
  CHMM="$TMP/chmm.bed"; tr -d '\r' < "$CHROMHMM_BED" > "$CHMM"
  BL="$TMP/blacklist.bed"; cut -f1-3 "$BLACKLIST" | tr -d '\r' | mainchr | sort -k1,1 -k2,2n | bedtools merge -i - > "$BL"
  get_states "$CHMM" "TssA TssFlnk TssFlnkU TssFlnkD" | bedtools intersect -a - -b "$BL" -v | sort -k1,1 -k2,2n > "$TMP/prom_anchor.bed"
  cut -f1-6 "$GENE_BODIES" | tr -d '\r' | mainchr | sort -k1,1 -k2,2n | bedtools intersect -a - -b "$BL" -v | sort -k1,1 -k2,2n > "$TMP/genes.bed"
  get_states "$CHMM" "Tx TxWk" > "$TMP/txBlocks.bed"
  bedtools coverage -a "$TMP/genes.bed" -b "$TMP/txBlocks.bed" | awk -F'\t' -v f="$MIN_BODY_TX_FRAC" '($NF+0)>=f{print $4}' | sort -u > "$TMP/actBody.names"
  awk -F'\t' -v w="$TSS_PROMOTER_WINDOW" 'BEGIN{OFS="\t"}{tss=($6=="-")?$3:$2; ws=tss-w; if(ws<0)ws=0; we=tss+w; if(we<=ws)we=ws+1; print $1,ws,we,$4,".",$6}' \
      "$TMP/genes.bed" | sort -k1,1 -k2,2n > "$TMP/tssWin.bed"
  bedtools intersect -a "$TMP/tssWin.bed" -b "$TMP/prom_anchor.bed" -u | cut -f4 | sort -u > "$TMP/promActive.names"
  comm -12 "$TMP/actBody.names" "$TMP/promActive.names" > "$TMP/active.names"
  awk -F'\t' 'NR==FNR{k[$1]=1;next} ($4 in k)' "$TMP/active.names" "$TMP/genes.bed" | sort -k1,1 -k2,2n > "$TMP/activeGenes.bed"
  # active gene body, active TSS +/- TSS_EXCLUDE_WINDOW removed
  awk -F'\t' 'NR==FNR{k[$1]=1;next} ($4 in k)' "$TMP/promActive.names" "$TMP/genes.bed" \
    | awk -F'\t' -v w="$TSS_EXCLUDE_WINDOW" 'BEGIN{OFS="\t"}{tss=($6=="-")?$3:$2; ws=tss-w; if(ws<0)ws=0; we=tss+w; if(we<=ws)we=ws+1; print $1,ws,we}' \
    | sort -k1,1 -k2,2n | bedtools merge -i - > "$TMP/activeTSS_excl.bed"
  sort -k1,1 -k2,2n "$TMP/activeGenes.bed" | bedtools merge -i - | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"HCT116_geneBody_"NR}' > "$TMP/gb_named.bed"
  tile_regions "$TMP/gb_named.bed" "$BIN_SIZE" "$BL" "$TMP/gb_tiled.bed"
  bedtools intersect -a "$TMP/gb_tiled.bed" -b "$TMP/activeTSS_excl.bed" -v > "$GB_BED"
  # Polycomb repressed: bivalent states kept only where they touch a core ReprPC/ReprPCWk domain
  get_states "$CHMM" "ReprPC ReprPCWk TssBiv EnhBiv" > "$TMP/repr_all.bed"
  get_states "$CHMM" "ReprPC ReprPCWk" > "$TMP/repr_core.bed"
  bedtools intersect -a "$TMP/repr_all.bed" -b "$TMP/repr_core.bed" -u | sort -k1,1 -k2,2n \
    | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"HCT116_polycomb_"NR}' > "$TMP/repr_named.bed"
  tile_regions "$TMP/repr_named.bed" "$BIN_SIZE" "$BL" "$PC_BED"
  [[ -s "$PC_BED" && -s "$GB_BED" ]] || { echo "ERROR: empty region set (check the ChromHMM state names)" >&2; exit 1; }
  printf '%s\n' "$SIG_REG" > "$PC_BED.signature"
fi
printf "  Polycomb-repressed bins: %d   active gene-body bins: %d\n" "$(wc -l < "$PC_BED")" "$(wc -l < "$GB_BED")"
# Heatmap gene-body group (all, or a random subset when N_GB_HEATMAP > 0)
GB_HM="$REG/HCT116_genebody_bins_heatmap.bed"
if [[ "$N_GB_HEATMAP" -gt 0 && "$(wc -l < "$GB_BED")" -gt "$N_GB_HEATMAP" ]]; then
  awk -v n="$N_GB_HEATMAP" -v N="$(wc -l < "$GB_BED")" 'BEGIN{srand(42)} { if (rand() < (n - k) / (N - NR + 1)) { print; k++ } }' "$GB_BED" > "$GB_HM.tmp"
else cp "$GB_BED" "$GB_HM.tmp"; fi
if [[ -s "$GB_HM" ]] && cmp -s "$GB_HM" "$GB_HM.tmp"; then rm -f "$GB_HM.tmp"; else mv "$GB_HM.tmp" "$GB_HM"; fi

# ─── PART 2: FRAGMENT COUNTS + GC + EZH2 PER POLYCOMB BIN ─────────────────────
echo "--- Fragment counts per Polycomb bin (multiBamSummary) ---"
for ENDS in Paired Single; do
  OUT="$DAT/counts_${ENDS}.tab"; bams=(); labs=()
  for i in "${!METHODS[@]}"; do
    if [[ "${METHOD_ENDS[$i]}" == "$ENDS" ]]; then bams+=("${METHOD_BAM[$i]}"); labs+=("${METHODS[$i]}"); fi
  done
  if [[ ${#bams[@]} -eq 0 ]]; then rm -f "$OUT" "$OUT.signature"; continue; fi
  if [[ "$ENDS" == "Single" ]]; then opts=(--extendReads 200); else opts=(--extendReads --samFlagInclude 64); fi
  SIG=$(printf 'multiBamSummary %s %s\n' "${opts[*]}" "${labs[*]}"; file_sig "$PC_BED" "${bams[@]}")
  if ! cache_ok "$OUT" "$SIG"; then
    echo "  ${ENDS}: ${labs[*]}"
    multiBamSummary BED-file --BED "$PC_BED" -b "${bams[@]}" --labels "${labs[@]}" "${opts[@]}" \
        -p "$THREADS" -o "$DAT/counts_${ENDS}.npz" --outRawCounts "$OUT" >"$DAT/counts_${ENDS}.log" 2>&1 \
      || { echo "ERROR: multiBamSummary failed ($ENDS) -- see $DAT/counts_${ENDS}.log" >&2; exit 1; }
    rm -f "$DAT/counts_${ENDS}.npz"; printf '%s\n' "$SIG" > "$OUT.signature"
  fi
done
for pair in "gc:$GC_BW" "ezh2:$EZH2_BW"; do
  k="${pair%%:*}"; bw="${pair#*:}"; OUT="$DAT/${k}_polycomb_bins.tab"
  SIG=$(printf 'multiBigwigSummary %s\n' "$k"; file_sig "$PC_BED" "$bw")
  if ! cache_ok "$OUT" "$SIG"; then
    multiBigwigSummary BED-file -b "$bw" --BED "$PC_BED" --labels "$k" -o "$DAT/${k}.npz" --outRawCounts "$OUT" -p "$THREADS" >/dev/null 2>&1 \
      || { echo "ERROR: multiBigwigSummary failed for $bw" >&2; exit 1; }
    rm -f "$DAT/${k}.npz"; printf '%s\n' "$SIG" > "$OUT.signature"
  fi
done

# ─── PART 3: HEATMAP MATRIX ───────────────────────────────────────────────────
export HM_MAT="$DAT/heatmap_polycomb_genebody_GC_DNase_ChIP_CnT_CnR_TIP.mat.gz"
HM_LABELS=("GC content" "DNase-seq" "H3K27me3 ChIP-seq" "H3K27me3 CUT&Tag" "H3K27me3 CUT&RUN" "H3K27me3 TIP-seq")
HM_SHORT=("GC content (%)" "DNase-seq" "ChIP-seq" "CUT&Tag" "CUT&RUN" "TIP-seq")
HM_BWS=("$GC_BW" "$DNASE_BW" "$BW_CHIP" "$BW_CNT" "$BW_CNR" "$BW_TIP")
HM_COLORS=("$GC_COLORS" "$DNASE_COLORS" "$MARK_COLORS" "$MARK_COLORS" "$MARK_COLORS" "$MARK_COLORS")
SIG_HM=$(printf 'reference-point center flank=%s bin=%s\n' "$HM_FLANK" "$HM_BINSIZE"; printf '%s\n' "${HM_LABELS[@]}"; file_sig "${HM_BWS[@]}" "$PC_BED" "$GB_HM")
if ! cache_ok "$HM_MAT" "$SIG_HM"; then
  echo "--- computeMatrix: Polycomb + active gene-body bins (centre +/-${HM_FLANK} bp, ${HM_BINSIZE} bp bins) ---"
  computeMatrix reference-point --referencePoint center -b "$HM_FLANK" -a "$HM_FLANK" --binSize "$HM_BINSIZE" \
    -R "$PC_BED" "$GB_HM" -S "${HM_BWS[@]}" --samplesLabel "${HM_LABELS[@]}" \
    --missingDataAsZero -p "$THREADS" -o "$HM_MAT" >"$DAT/computeMatrix.log" 2>&1 \
    || { echo "ERROR: computeMatrix failed -- see $DAT/computeMatrix.log" >&2; exit 1; }
  printf '%s\n' "$SIG_HM" > "$HM_MAT.signature"
fi
{ printf 'column\tlabel\tbigwig\n'; for i in "${!HM_LABELS[@]}"; do printf '%d\t%s\t%s\n' "$((i + 1))" "${HM_LABELS[$i]}" "${HM_BWS[$i]}"; done; } > "$TAB/A_heatmap_columns.tsv"

# ─── PART 4: R (Panel B, Panel C loci, Panel A limits + figure, captions) ─────
cat > "$SCR/07_figures.R" <<'REOF'
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(jsonlite) })
E <- function(k, d = "") { v <- Sys.getenv(k); if (nzchar(v)) v else d }
DAT <- E("DAT"); FIG <- E("FIG"); TAB <- E("TAB"); OUT <- E("OUT_DIR")
CAPF <- as.numeric(E("HEATMAP_COLOR_CAP_FRACTION", "0.03")); GC_STEP <- as.numeric(E("GC_STEP", "2"))
MIN_N <- as.integer(E("MIN_N_POINT", "30")); NB <- as.integer(E("N_BOOT", "200"))
NAMES <- c(chip = "ChIP-seq", cnt = "CUT&Tag", cnr = "CUT&RUN", tip = "TIP-seq")
COL <- c(chip = "#3936ff", cnt = "#ff3b3b", cnr = "#E08A00", tip = "#1D7874")
th <- theme_classic(base_size = 9) + theme(plot.title = element_text(size = 9, face = "bold"), strip.background = element_blank(),
                                           strip.text = element_text(face = "bold"))
msg <- function(...) cat("  [07]", sprintf(...), "\n")
CAP <- list()
set.seed(42)

rd <- function(path) {   # deepTools --outRawCounts reader
  h <- readLines(path, n = 1); nm <- gsub("^'|'$", "", trimws(strsplit(sub("^#", "", h), "\t")[[1]]))
  d <- fread(path, skip = 1, header = FALSE, sep = "\t", na.strings = c("nan", "NA", ""))
  setnames(d, c("chr", "start", "end", nm[-(1:3)])); d
}

# ---------------- per-bin table ----------------
P <- fread(E("PC_BED"), header = FALSE, select = 1:4, col.names = c("chr", "start", "end", "bin_id"))
for (f in file.path(DAT, c("counts_Paired.tab", "counts_Single.tab"))) if (file.exists(f)) P <- merge(P, rd(f), by = c("chr", "start", "end"), all.x = TRUE)
P <- merge(P, rd(file.path(DAT, "gc_polycomb_bins.tab")), by = c("chr", "start", "end"), all.x = TRUE)
P <- merge(P, rd(file.path(DAT, "ezh2_polycomb_bins.tab")), by = c("chr", "start", "end"), all.x = TRUE)
for (m in names(NAMES)) if (m %in% names(P)) set(P, which(!is.finite(P[[m]])), m, 0)
stopifnot(all(names(NAMES) %in% names(P)))
P <- P[is.finite(gc)]
setorder(P, chr, start)
N_PC <- nrow(P)
msg("Polycomb bins: %d; fragments per method: %s", N_PC, paste(sprintf("%s %s", NAMES, format(round(colSums(P[, names(NAMES), with = FALSE])), big.mark = ",")), collapse = "; "))
fwrite(P, file.path(TAB, "polycomb_bins_raw_counts_GC_EZH2.tsv.gz"), sep = "\t")

# ================= Panel B: raw log2 ratio vs GC within EZH2 quintiles =================
PR <- rbindlist(lapply(strsplit(strsplit(E("PAIRS"), "[ ,]+")[[1]], ":"), function(x) data.table(A = x[1], B = x[2])))
PR[, cmp := paste0(A, "_vs_", B)][, title := paste0(NAMES[A], " / ", NAMES[B])]
Q <- P[is.finite(ezh2)]
Q[, ez_q := as.integer(ceiling(5 * frank(ezh2, ties.method = "first") / .N))]
Q[, gcb := round(gc / GC_STEP) * GC_STEP]
if (nzchar(E("GC_PLOT_LO"))) Q <- Q[gcb >= as.numeric(E("GC_PLOT_LO"))]
if (nzchar(E("GC_PLOT_HI"))) Q <- Q[gcb <= as.numeric(E("GC_PLOT_HI"))]
QS <- Q[, .(n_bins = .N, ezh2_fc_min = min(ezh2), ezh2_fc_median = median(ezh2), ezh2_fc_max = max(ezh2)), by = ez_q][order(ez_q)]
fwrite(QS, file.path(TAB, "B_EZH2_quintiles.tsv"), sep = "\t")

cells <- function(D, a, b, by) {   # log2(sum A / sum B) per cell, cells with >= MIN_N bins
  C <- D[, .(sa = sum(get(a)), sb = sum(get(b)), n = .N), by = by][n >= MIN_N & sa > 0 & sb > 0]
  C[, M := log2(sa / sb)][]
}
slope <- function(C) if (nrow(C) >= 3) unname(coef(lm(M ~ I(gcb / 10), data = C, weights = n))[2]) else NA_real_
fit_all <- function(D) {   # slopes per quintile (1-5) and over all bins (0), every pair
  rbindlist(lapply(seq_len(nrow(PR)), function(i) {
    Cq <- cells(D, PR$A[i], PR$B[i], c("ez_q", "gcb")); C0 <- cells(D, PR$A[i], PR$B[i], "gcb")
    rbind(Cq[, .(slope = slope(.SD)), by = ez_q], data.table(ez_q = 0L, slope = slope(C0)))[, cmp := PR$cmp[i]]
  }))
}
DD <- rbindlist(lapply(seq_len(nrow(PR)), function(i) cells(Q, PR$A[i], PR$B[i], c("ez_q", "gcb"))[, `:=`(cmp = PR$cmp[i], title = PR$title[i])]))
SL <- fit_all(Q)
msg("bootstrap: %d resamples of bins within each EZH2 quintile", NB)
BT <- rbindlist(lapply(seq_len(NB), function(b) fit_all(Q[, .SD[sample.int(.N, .N, replace = TRUE)], by = ez_q])[, boot := b]))
CI <- BT[, .(ci_lo = quantile(slope, 0.025, na.rm = TRUE), ci_hi = quantile(slope, 0.975, na.rm = TRUE), boot_se = sd(slope, na.rm = TRUE)), by = .(cmp, ez_q)]
SL <- merge(SL, CI, by = c("cmp", "ez_q"))[, title := PR$title[match(cmp, PR$cmp)]][order(match(cmp, PR$cmp), ez_q)]
# Does the GC slope depend on EZH2? Q5 - Q1 slope difference with bootstrap CI
DIF <- dcast(BT[ez_q %in% c(1L, 5L)], cmp + boot ~ ez_q, value.var = "slope")
setnames(DIF, c("1", "5"), c("q1", "q5"))
DIF <- DIF[, .(q5_minus_q1 = NA_real_, ci_lo = quantile(q5 - q1, 0.025, na.rm = TRUE), ci_hi = quantile(q5 - q1, 0.975, na.rm = TRUE)), by = cmp]
DIF[, q5_minus_q1 := SL[ez_q == 5]$slope[match(cmp, SL[ez_q == 5]$cmp)] - SL[ez_q == 1]$slope[match(cmp, SL[ez_q == 1]$cmp)]]
fwrite(SL[, .(cmp, title, ez_q, slope_log2_per_10pct_gc = slope, ci_lo, ci_hi, boot_se)], file.path(TAB, "B_GC_slope_by_EZH2_quintile.tsv"), sep = "\t")
fwrite(DIF, file.path(TAB, "B_GC_slope_Q5_minus_Q1.tsv"), sep = "\t")
fwrite(DD[, .(cmp, title, ez_q, gc_bin = gcb, n_bins = n, sum_A = sa, sum_B = sb, log2_ratio = M)], file.path(TAB, "B_raw_log2ratio_by_GC_and_EZH2_quintile.tsv"), sep = "\t")

QC <- c("#d9c4ec", "#b38bd9", "#8c52c6", "#6a2ca8", "#3f0d73")
SPAN <- max(DD[, diff(range(M)), by = cmp]$V1) * 1.1      # same y span (log2 units) in every ratio panel
XL <- range(DD$gcb)
pB <- lapply(seq_len(nrow(PR)), function(i) {
  d <- DD[cmp == PR$cmp[i]]; s <- SL[cmp == PR$cmp[i] & ez_q > 0]; mid <- mean(range(d$M))
  lab <- setNames(sprintf("Q%d (%+.2f)", s$ez_q, s$slope), s$ez_q)
  ggplot(d, aes(gcb, M, colour = factor(ez_q), group = ez_q)) + geom_line(linewidth = 0.8) + geom_point(size = 1) +
    scale_colour_manual(values = setNames(QC, 1:5), labels = lab, name = "EZH2 quintile\n(GC slope)") +
    coord_cartesian(xlim = XL, ylim = mid + c(-0.5, 0.5) * SPAN) +
    labs(x = "bin GC content (%)", y = sprintf("log2(%s / %s)\nraw fragment counts", NAMES[PR$A[i]], NAMES[PR$B[i]]), title = PR$title[i]) +
    th + theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1), legend.key.height = unit(7, "pt"),
               legend.text = element_text(size = 6), legend.title = element_text(size = 6), legend.background = element_blank())
})
pcol <- setNames(COL[PR$A], PR$cmp); pcol[PR$A == "cnt" & PR$B == "tip"] <- "#8B1A1A"; pcol[PR$A == "cnt" & PR$B == "cnr"] <- "#B5651D"
pS <- ggplot(SL[ez_q > 0], aes(factor(ez_q), slope, colour = cmp, group = cmp)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(position = position_dodge(0.4)) + geom_point(position = position_dodge(0.4)) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.2, position = position_dodge(0.4)) +
  scale_colour_manual(values = pcol, breaks = PR$cmp, labels = setNames(PR$title, PR$cmp), name = NULL) +
  labs(x = "EZH2 quintile (1 = lowest)", y = "GC slope (log2 per +10% GC)\nbootstrap 95% CI", title = "GC slope at matched EZH2") +
  th + theme(legend.position = "right", legend.text = element_text(size = 7), legend.key.height = unit(9, "pt"))
figB <- wrap_plots(c(pB, list(pS)), nrow = 1, widths = c(rep(1, nrow(PR)), 1.25)) +
  plot_annotation(title = "HCT116 H3K27me3, Polycomb-repressed 3 kb bins: raw signal ratio vs GC at matched EZH2 occupancy",
                  subtitle = sprintf("Each point = log2(sum of fragments A / sum B) over the bins in one EZH2 ChIP-seq (ENCFF094GQI) quintile x %g%% GC cell (>= %d bins); no normalisation, y offset arbitrary; all ratio panels span %.1f log2 units",
                                     GC_STEP, MIN_N, SPAN))
for (ext in c("pdf", "png")) ggsave(file.path(FIG, paste0("B_raw_log2ratio_vs_GC_by_EZH2_quintile.", ext)), figB, width = 3.7 * nrow(PR) + 5, height = 3.8, dpi = 300)
CAP$SL <- SL; CAP$DIF <- DIF; CAP$QS <- QS

# ================= Panel C: genome-browser candidate loci =================
W <- as.integer(E("WIN_BINS", "10")); MINR <- as.numeric(E("MIN_GC_RANGE", "12"))
chip_min <- quantile(P$chip, as.numeric(E("CHIP_MIN_QUANTILE", "0.5")))
P[, run := cumsum(c(TRUE, chr[-1] != chr[-.N] | start[-1] != end[-.N]))]
lr <- function(a, b) log2((a + 1) / (b + 1))
idx_starts <- P[, .(first = .I[1], len = .N), by = run][len >= W]
cand <- rbindlist(lapply(seq_len(nrow(idx_starts)), function(r) {
  f <- idx_starts$first[r]; L <- idx_starts$len[r]
  rbindlist(lapply(seq(f, f + L - W), function(s) {
    ii <- s:(s + W - 1); g <- P$gc[ii]; rg <- max(g) - min(g)
    if (rg < MINR || median(P$chip[ii]) < chip_min) return(NULL)
    sp <- function(a, b) suppressWarnings(cor(g, lr(P[[a]][ii], P[[b]][ii]), method = "spearman"))
    data.table(i0 = s, i1 = s + W - 1, gc_min = min(g), gc_max = max(g), gc_range = rg,
               rho_cnt_chip = sp("cnt", "chip"), rho_cnt_tip = sp("cnt", "tip"), rho_tip_chip = sp("tip", "chip"), rho_cnr_chip = sp("cnr", "chip"),
               chip_median = median(P$chip[ii]), ezh2_median = median(P$ezh2[ii], na.rm = TRUE))
  }))
}))
msg("browser candidates: %d windows of %d bins pass GC range >= %g%% and median ChIP >= %.0f fragments", nrow(cand), W, MINR, chip_min)
PAD <- as.integer(E("UCSC_PAD", "15000"))
if (nrow(cand)) {
  cand[, score := gc_range * pmax(0, (rho_cnt_chip + rho_cnt_tip) / 2)]
  setorder(cand, -score)
  keep <- integer(); used <- logical(N_PC)               # greedy, non-overlapping (incl. one window of margin)
  for (k in seq_len(nrow(cand))) {
    rr <- max(1, cand$i0[k] - W):min(N_PC, cand$i1[k] + W)
    if (!any(used[rr]) && cand$score[k] > 0) { keep <- c(keep, k); used[cand$i0[k]:cand$i1[k]] <- TRUE }
    if (length(keep) >= as.integer(E("N_CANDIDATES", "25"))) break
  }
  CD <- cand[keep][, rank := .I]
  CD[, `:=`(chr = P$chr[i0], start = P$start[i0], end = P$end[i1])]
  CD[, `:=`(window = sprintf("%s:%d-%d", chr, start + 1, end), ucsc_position = sprintf("%s:%d-%d", chr, pmax(1, start - PAD + 1), end + PAD))]
  gb <- fread(E("GENE_BODIES"), header = FALSE, select = 1:4, col.names = c("chr", "start", "end", "gene"))
  setkey(gb, chr, start, end)
  ov <- foverlaps(CD[, .(rank, chr, start = start - PAD, end = end + PAD)], gb, nomatch = 0L)
  gn <- ov[, .(genes = paste(head(unique(gene), 6), collapse = ",")), by = rank]
  CD <- merge(CD, gn, by = "rank", all.x = TRUE)[order(rank)]
  fwrite(CD[, .(rank, window, ucsc_position, genes, gc_min = round(gc_min, 1), gc_max = round(gc_max, 1), gc_range = round(gc_range, 1),
                rho_cnt_chip = round(rho_cnt_chip, 2), rho_cnt_tip = round(rho_cnt_tip, 2), rho_tip_chip = round(rho_tip_chip, 2), rho_cnr_chip = round(rho_cnr_chip, 2),
                chip_median, ezh2_median = round(ezh2_median, 2), score = round(score, 2))], file.path(TAB, "C_browser_candidate_loci.tsv"), sep = "\t")
  CAP$CD <- CD
} else CD <- data.table()

# ================= Panel A: per-column heatmap limits (05 rule) =================
mf <- E("HM_MAT"); con <- gzfile(mf); h <- readLines(con, n = 1); close(con)
meta <- fromJSON(sub("^@", "", h)); sb <- meta$sample_boundaries; sl <- meta$sample_labels; gbnd <- meta$group_boundaries
M <- fread(cmd = paste("gzip -dc", shQuote(mf), "| tail -n +2"), header = FALSE, sep = "\t", na.strings = c("nan", "-nan", "NA"))
vals <- as.matrix(M[, -(1:6)]); vals[!is.finite(vals)] <- 0
LIM <- rbindlist(lapply(seq_along(sl), function(i) {
  m <- vals[, (sb[i] + 1):sb[i + 1]]
  zx <- as.numeric(quantile(m, 1 - CAPF)); if (!is.finite(zx) || zx <= 0) zx <- 1
  zn <- if (i == 1) as.numeric(quantile(m, CAPF)) else 0; if (!is.finite(zn) || zn < 0 || zn >= zx) zn <- 0
  if (i == 1 && nzchar(E("GC_ZMIN")) && nzchar(E("GC_ZMAX"))) { zn <- as.numeric(E("GC_ZMIN")); zx <- as.numeric(E("GC_ZMAX")) }
  data.table(column = sl[i], zmin = signif(zn, 4), zmax = signif(zx, 4))
}))
fwrite(LIM, file.path(DAT, "heatmap_column_limits.tsv"), sep = "\t")
gcv <- rowMeans(vals[, (sb[1] + 1):sb[2], drop = FALSE])
HG <- data.table(group = rep(c("Polycomb-repressed", "Active gene body"), diff(gbnd)), gc = gcv)[, .(n_bins = .N, gc_median = median(gc), gc_p01 = quantile(gc, 0.01), gc_p99 = quantile(gc, 0.99)), by = group]
fwrite(HG, file.path(TAB, "A_heatmap_region_groups.tsv"), sep = "\t")
CAP$HG <- HG; CAP$LIM <- LIM

# ================= Panel A: horizontal GC-sorted heatmaps + binned average-signal lines =================
# Six dataset tracks in a 3-column x 2-row grid. Each track: line (binned average signal) above a heatmap strip,
# Polycomb-repressed bins left, active gene-body bins right; x = bins in GC order; heatmap y = bin centre +/- flank.
fn <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
FLANK <- as.numeric(E("HM_FLANK", "1500")); WIN <- as.numeric(E("HM_BINSIZE", "25"))
SHORT <- strsplit(E("HM_SHORT_LABELS", paste(sl, collapse = "|")), "|", fixed = TRUE)[[1]]
PALS <- lapply(strsplit(E("HM_COLOR_LIST"), "|", fixed = TRUE)[[1]], function(x) trimws(strsplit(x, ",")[[1]]))
LCOL <- trimws(strsplit(E("LINE_COLORS", "#51127c,#02C49B,#3936ff,#ff3b3b,#E08A00,#1D7874"), ",")[[1]])
stopifnot(length(SHORT) == length(sl), length(PALS) == length(sl), length(LCOL) >= length(sl), length(gbnd) == 3)
KEYS <- c(gc = 1L, dnase = 2L, chip = 3L, cnt = 4L, cnr = 5L, tip = 6L)       # matrix column order (HM_LABELS)
TORD <- tolower(trimws(strsplit(E("HM_TRACK_ORDER", "GC,CnT,TIP,ChIP,CnR,DNase"), "[ ,]+")[[1]]))
if (!length(TORD) || !all(TORD %in% names(KEYS)) || anyDuplicated(TORD)) stop("HM_TRACK_ORDER: use each of GC DNase ChIP CnT CnR TIP at most once")
TORD <- unname(KEYS[TORD])                                       # matrix columns in display order
ASC <- tolower(E("HM_GC_ORDER", "descending")) == "ascending"
ORDER_TXT <- if (ASC) "low to high" else "high to low"
MAXC <- as.integer(E("HM_MAX_COLUMNS", "2000")); NPT <- as.integer(E("LINE_N_POINTS", "100"))
FROM0 <- E("LINE_Y_FROM_ZERO", "1") == "1"
GRP <- c("Polycomb-repressed", "Active gene body")
ng <- diff(gbnd); grp_of_row <- rep(seq_along(ng), ng)
K <- max(1L, as.integer(ceiling(sum(ng) / MAXC)))              # bins averaged per heatmap column (same in both groups)
BPP <- max(1L, as.integer(ceiling(ng[1] / NPT)))               # bins averaged per line point (same in both groups)
ORD <- lapply(seq_along(ng), function(g) { ii <- which(grp_of_row == g); ii[order(gcv[ii], decreasing = !ASC)] })
msg("Panel A: %s Polycomb + %s gene-body bins, GC %s; K = %d bin(s) per heatmap column, BPP = %d bins per line point",
    fn(ng[1]), fn(ng[2]), ORDER_TXT, K, BPP)
blockmean <- function(m, id) rowsum(m, id, reorder = TRUE) / as.vector(table(id))
npos <- diff(sb)[1]; posx <- (-FLANK + (seq_len(npos) - 0.5) * (2 * FLANK / npos)) / 1000   # kb
HEAT <- list(); LINE <- list(); HCOLS <- list()
for (s in seq_along(sl)) {
  cols <- (sb[s] + 1):sb[s + 1]
  for (g in seq_along(ng)) {
    ii <- ORD[[g]]; m <- vals[ii, cols, drop = FALSE]; r <- seq_along(ii)
    hid <- ceiling(r / K); hb <- blockmean(m, hid)              # heatmap: K consecutive GC-ranked bins per column
    if (s == 1) HCOLS[[g]] <- as.vector(table(hid))
    HEAT[[length(HEAT) + 1]] <- data.table(ds = s, grp = g, x = rep((seq_len(nrow(hb)) - 0.5) * K + 0.5, ncol(hb)),
                                           y = rep(posx, each = nrow(hb)), v = as.vector(hb))
    lb <- ceiling(r / BPP); nl <- max(lb)
    if (nl > 1 && sum(lb == nl) < BPP / 2) lb[lb == nl] <- nl - 1L  # fold a small last group into its neighbour
    Lg <- data.table(lb = lb, r = r, sig = rowMeans(m), gc = gcv[ii])[   # sig = mean signal over the whole 3 kb bin
      , .(x = mean(r), n_bins = .N, gc_mean = mean(gc), signal_mean = mean(sig)), by = lb]
    LINE[[length(LINE) + 1]] <- data.table(ds = s, grp = g, Lg)
  }
}
HEAT <- rbindlist(HEAT); LINE <- rbindlist(LINE)
fwrite(LINE[, .(dataset = sl[ds], group = GRP[grp], point = lb, rank_mid = x, n_bins, gc_mean = round(gc_mean, 3), signal_mean = signif(signal_mean, 5))],
       file.path(TAB, "A_heatmap_line_profiles.tsv"), sep = "\t")

FS <- as.numeric(E("HM_FONT_PT", "6"))
gc_breaks <- function(g) {   # x ticks: rank at which the ordered bins first reach each 10% GC step
  gs <- gcv[ORD[[g]]]; vs <- seq(ceiling(min(gs) / 10) * 10, floor(max(gs) / 10) * 10, by = 10)
  rk <- vapply(vs, function(v) { w <- if (ASC) which(gs >= v) else which(gs <= v); if (length(w)) as.numeric(w[1]) else NA_real_ }, 0)
  ok <- is.finite(rk) & rk > 0.04 * length(gs) & rk < 0.96 * length(gs)
  list(breaks = rk[ok], labels = paste0(vs[ok], "%"))
}
thA <- theme_classic(base_size = FS - 1) +
  theme(plot.title = element_text(size = FS, face = "bold", margin = margin(0, 0, 1, 0)), plot.title.position = "panel",
        axis.text = element_text(size = FS - 1, colour = "black"), axis.title = element_text(size = FS - 1),
        axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25), axis.ticks.length = unit(1.2, "pt"),
        plot.margin = margin(0.5, 1, 0.5, 1))
no_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
blank <- function() plot_spacer() + theme(plot.margin = margin(0, 0, 0, 0))   # default spacer margins (5.5 pt) would widen every grid column
fmtz <- function(z) formatC(signif(z, 3), format = "fg", digits = 3)
YL <- list()
# One column per dataset (own y axis and colour scale, shared by both rows); row 1 = Polycomb-repressed, row 2 = active gene body.
cell <- function(s, g) {         # returns list(line, heatmap) for dataset s, region set g
  Ls <- LINE[ds == s]                                           # y limits from both region sets of the dataset
  yl <- range(Ls$signal_mean); yl <- yl + c(-1, 1) * 0.08 * diff(yl)
  if (FROM0 && s > 1) yl[1] <- 0
  if (!all(is.finite(yl)) || diff(yl) <= 0) yl <- range(c(0, Ls$signal_mean, 1))
  YL[[s]] <<- yl
  ybr <- pretty(yl, n = 2); ybr <- ybr[ybr >= yl[1] & ybr <= yl[2]]
  zl <- c(LIM$zmin[s], LIM$zmax[s])
  first <- s == TORD[1]
  ln <- ggplot(Ls[grp == g], aes(x, signal_mean)) + geom_line(colour = LCOL[s], linewidth = 0.45) +
    scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = ybr) +
    coord_cartesian(xlim = c(0.5, ng[g] + 0.5), ylim = yl, expand = FALSE) + labs(x = NULL, y = NULL) + thA + no_x +
    theme(panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.2), plot.margin = margin(0.5, 1, 3, 1))
  if (g == 1) ln <- ln + labs(title = SHORT[s])                   # dataset names head the columns
  b <- gc_breaks(g)
  hm <- ggplot(HEAT[ds == s & grp == g], aes(x, y, fill = v)) + geom_raster() +
    scale_fill_gradientn(colours = PALS[[s]], limits = zl, oob = scales::squish, guide = "none") +
    scale_x_continuous(breaks = b$breaks, labels = b$labels) +
    scale_y_continuous(breaks = c(-FLANK, 0, FLANK) / 1000, labels = c(sprintf("-%g", FLANK / 1000), "0", sprintf("+%g", FLANK / 1000))) +
    coord_cartesian(xlim = c(0.5, ng[g] + 0.5), expand = FALSE) + labs(x = NULL, y = NULL) + thA +
    theme(plot.margin = margin(3, 1, 0.5, 1))
  if (!first) hm <- hm + no_y                                    # heatmap position labels only on the first column
  list(ln, hm)
}
cbar <- function(s) {            # one colour bar per dataset, next to the Polycomb heatmap (scale shared by both rows)
  zl <- c(LIM$zmin[s], LIM$zmax[s])
  ggplot(data.table(y = seq(zl[1], zl[2], length.out = 101)), aes(1, y, fill = y)) + geom_raster() +
    scale_fill_gradientn(colours = PALS[[s]], limits = zl, guide = "none") +
    scale_x_continuous(expand = c(0, 0), breaks = NULL) +
    scale_y_continuous(position = "right", breaks = zl, labels = fmtz(zl), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + thA + theme(axis.line = element_blank(), plot.margin = margin(3, 0.5, 0.5, 1.5))
}
rowlab <- function(g) ggplot() + annotate("text", x = 0, y = 0, label = sprintf("%s\n(n = %s)", GRP[g], fn(ng[g])), angle = 90,
                                          size = (FS - 0.5) / .pt, fontface = "bold", lineheight = 0.9) +
  coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE) + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
ND <- length(TORD)
# grid: column 1 = row labels; per dataset: panel, colour bar, gap (no gap after the last); rows: line, heatmap, gap, line, heatmap
pcol <- function(k) 2 + 3 * (k - 1)
AREAS <- list(); PL <- list()
add <- function(p, t, l, b = t, r = l) { PL[[length(PL) + 1]] <<- p; AREAS[[length(AREAS) + 1]] <<- area(t, l, b, r) }
for (g in seq_along(ng)) {
  r0 <- if (g == 1) 1 else 4
  add(rowlab(g), r0, 1, r0 + 1, 1)
  for (k in seq_len(ND)) {
    s <- TORD[k]; cc <- cell(s, g)
    add(cc[[1]], r0, pcol(k)); add(cc[[2]], r0 + 1, pcol(k))
    if (g == 1) add(cbar(s), r0 + 1, pcol(k) + 1)
  }
}
NCOL <- 1 + 3 * ND - 1
WCOL <- c(0.20, rep(c(1, 0.06, 0.07), ND))[seq_len(NCOL)]
figA <- wrap_plots(PL, design = do.call(c, AREAS), widths = WCOL, heights = c(1.15, 1, 0.30, 1.15, 1))
WCM <- as.numeric(E("HM_FIG_WIDTH_CM", "18")); HCM <- as.numeric(E("HM_FIG_HEIGHT_CM", "7"))
for (ext in c("pdf", "png")) {
  f <- file.path(FIG, paste0("A_heatmap_GC_sorted_polycomb_genebody.", ext))
  if (ext == "pdf") ggsave(f, figA, device = "pdf", width = WCM, height = HCM, units = "cm", useDingbats = FALSE)   # editable text in Illustrator
  else ggsave(f, figA, width = WCM, height = HCM, units = "cm", dpi = 600)
}

# ---- plain-text summary of how the heatmap image and the lines were made ----
ncolsK <- vapply(HCOLS, length, 0L); lastK <- vapply(HCOLS, function(x) tail(x, 1), 0L)
LG <- LINE[ds == 1, .(n_points = .N, min_bins = min(n_bins), max_bins = max(n_bins), last_bins = n_bins[.N]), by = grp][order(grp)]
grp_line <- function(g) {
  d <- LG[grp == g]
  sprintf("    %-20s %s bins -> %d line points; every point averages %d bins%s",
          paste0(GRP[g], ":"), fn(ng[g]), d$n_points, BPP,
          if (d$last_bins != BPP) sprintf(", except the last point, which averages %d bins", d$last_bins) else "")
}
grp_heat <- function(g) sprintf("    %-20s %s bins -> %d heatmap columns; every column averages %d bin(s)%s",
                                paste0(GRP[g], ":"), fn(ng[g]), ncolsK[g], K,
                                if (lastK[g] != K) sprintf(", except the last column, which averages %d bin(s)", lastK[g]) else "")
SUMM <- c(
  "PANEL A HEATMAP: HOW IT WAS MADE",
  sprintf("Written by 07_ChIPvsTIPvsCnTvsCnR.sh on %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "",
  "REGIONS",
  sprintf("  Polycomb-repressed 3 kb bins: n = %s (top row)", fn(ng[1])),
  sprintf("  Active gene-body 3 kb bins:   n = %s (bottom row)", fn(ng[2])),
  sprintf("  Order: within each region set, bins are sorted by GC content (mean of the gc5Base track over the bin), %s from left to right.", ORDER_TXT),
  "",
  "HEATMAP IMAGE",
  sprintf("  K = %d consecutive GC-ranked bins are averaged into each heatmap column (the same K in both region sets).", K),
  sprintf("  K = ceiling((n Polycomb + n gene body) / HM_MAX_COLUMNS) = ceiling((%s + %s) / %d) = %d.", fn(ng[1]), fn(ng[2]), MAXC, K),
  grp_heat(1), grp_heat(2),
  sprintf("  Vertical axis: %d windows of %g bp from %g kb below to %g kb above the bin centre; each value is the mean signal in the window (deepTools computeMatrix).",
          npos, WIN, FLANK / 1000, FLANK / 1000),
  sprintf("  For the legend: \"each heatmap column is the average of %d consecutive bins\".", K),
  "",
  "AVERAGE-SIGNAL LINE (above each heatmap)",
  sprintf("  Step 1: for every bin, the mean of its %d windows = the mean signal over the whole 3 kb bin.", npos),
  sprintf("  Step 2: the bins, in GC order, are split into consecutive groups of BPP = %d bins; each line point is the mean of the step-1 values of one group,", BPP),
  "          plotted at the group's mean rank. The gene-body line uses the same BPP.",
  sprintf("  BPP = ceiling(n Polycomb / LINE_N_POINTS) = ceiling(%s / %d) = %d.", fn(ng[1]), NPT, BPP),
  grp_line(1), grp_line(2),
  "  (A last group smaller than BPP/2 is merged into the group before it.)",
  "  No smoothing is applied.",
  sprintf("  For the legend: \"averaged across consecutive groups of %d bins\".", BPP),
  "",
  "SCALES (each dataset has its own; libraries are not normalised to each other)",
  sprintf("  Colour scale: 0 to the %g%% quantile of all values in the dataset's matrix (both region sets pooled; higher values shown in the top colour);", 100 * (1 - CAPF)),
  sprintf("  GC content from its %g%% to %g%% quantile. Line y axis: shared by the two rows (region sets) of a dataset; %s.",
          100 * CAPF, 100 * (1 - CAPF), if (FROM0) "starts at 0 for signal tracks, GC axis fits the data" else "fits the data"),
  sprintf("  %-20s %12s %12s %12s %12s", "dataset", "colour_min", "colour_max", "line_y_min", "line_y_max"),
  vapply(seq_along(sl), function(s) sprintf("  %-20s %12s %12s %12s %12s", SHORT[s], fmtz(LIM$zmin[s]), fmtz(LIM$zmax[s]), fmtz(YL[[s]][1]), fmtz(YL[[s]][2])), ""),
  "",
  "LAYOUT",
  sprintf("  Rows: Polycomb-repressed (top), active gene body (bottom). Columns, left to right: %s", paste(SHORT[TORD], collapse = ", ")),
  "  Each column has one colour bar (next to the Polycomb heatmap); the colour scale and the line y axis are shared by the two rows.",
  sprintf("  Figure size: %g x %g cm (final print size; text %g pt titles, %g pt axis labels). Line values: tables/A_heatmap_line_profiles.tsv",
          WCM, HCM, FS, FS - 1))
writeLines(SUMM, file.path(TAB, "A_heatmap_summary.txt"))
CAP$K <- K; CAP$BPP <- BPP; CAP$ORDER_TXT <- ORDER_TXT

# ================= captions =================
f2 <- function(x) sprintf("%+.2f", x); fn <- function(x) format(x, big.mark = ",")
slr <- function(k) { d <- SL[cmp == k & ez_q > 0]; sprintf("%s to %s", f2(min(d$slope)), f2(max(d$slope))) }
dif <- function(k) { d <- DIF[cmp == k]; sprintf("%s (95%% CI %s to %s)", f2(d$q5_minus_q1), f2(d$ci_lo), f2(d$ci_hi)) }
lim <- function(k) LIM[column == k]
cap <- c("# Figure captions (HCT116 H3K27me3; numbers filled in by 07_ChIPvsTIPvsCnTvsCnR.sh)", "",
  "**Panel A. H3K27me3 signal of four profiling methods over Polycomb-repressed and active gene-body regions, sorted by GC content.**",
  sprintf("GC content, DNase-seq and raw H3K27me3 signal from ChIP-seq, CUT&Tag, CUT&RUN and TIP-seq in HCT116 cells over all Polycomb-repressed 3 kb bins (ChromHMM ReprPC/ReprPCWk; n = %s; top row) and active gene-body 3 kb bins (n = %s; bottom row; background reference). Within each region set, bins are ordered by GC content from %s (left to right). For each dataset, the line shows the average signal (mean over each 3 kb bin, averaged across consecutive groups of %s bins), and the heatmap below shows the signal across each bin (centre -%s to +%s kb, %s bp resolution; each heatmap column is the average of %s consecutive bins). The two rows of a dataset share one y axis and one colour scale. Each dataset has its own y axis and colour scale (signal from 0 to its %g%% quantile; GC content %s%% to %s%%), because the libraries are not normalised to each other; only the change in signal with GC content is compared between methods. (Details: tables/A_heatmap_summary.txt.)",
          fn(HG[group == "Polycomb-repressed"]$n_bins), fn(HG[group == "Active gene body"]$n_bins), CAP$ORDER_TXT,
          fn(CAP$BPP), as.numeric(E("HM_FLANK", "1500")) / 1000, as.numeric(E("HM_FLANK", "1500")) / 1000, E("HM_BINSIZE", "25"), fn(CAP$K),
          100 * (1 - CAPF), lim("GC content")$zmin, lim("GC content")$zmax), "",
  "**Panel B. The GC dependence of the signal ratio between methods is the same at every level of PRC2 occupancy.**",
  sprintf("Polycomb-repressed 3 kb bins were split into quintiles of EZH2 ChIP-seq fold change (ENCODE ENCFF094GQI; an occupancy measure independent of the four H3K27me3 datasets). For each quintile and %g%% GC interval (>= %d bins), the log2 ratio of summed raw fragment counts between two methods is plotted against bin GC content. No normalisation is applied, so the vertical position of each line is arbitrary (set by sequencing depth); only the slope is interpreted. GC slopes (log2 per +10%% GC) across EZH2 quintiles: %s. Difference in slope between the highest and lowest EZH2 quintile: %s. Right, slope per quintile with bootstrap 95%% CI (%d resamples of bins).",
          GC_STEP, MIN_N, paste(sprintf("%s %s", PR$title, vapply(PR$cmp, slr, "")), collapse = "; "),
          paste(sprintf("%s %s", PR$title, vapply(PR$cmp, dif, "")), collapse = "; "), NB), "",
  "**Panel C. Genome-browser view of a Polycomb-repressed domain with variable GC content.**",
  "UCSC Genome Browser view of [locus chosen from tables/C_browser_candidate_loci.tsv; genes]. Tracks: GC content (5 bp), DNase-seq, and raw H3K27me3 coverage from ChIP-seq, CUT&Tag, CUT&RUN and TIP-seq (TIP-seq T7 duplicates removed). [Describe: CUT&Tag signal follows the GC-rich segments of the domain and drops over AT-rich segments where ChIP-seq, CUT&RUN and TIP-seq remain.]")
writeLines(cap, file.path(OUT, "figure_captions.md"))
cat("\n== Panel B: GC slope (log2 per +10% GC) by EZH2 quintile (0 = all bins) ==\n")
print(dcast(SL, title ~ ez_q, value.var = "slope", fun.aggregate = function(x) round(x, 3)))
cat("\n== Panel B: Q5 - Q1 slope difference ==\n"); print(DIF[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
if (nrow(CD)) { cat("\n== Panel C: top browser candidates ==\n"); print(head(CD[, .(rank, window, genes = substr(genes, 1, 40), gc_range = round(gc_range, 1), rho_cnt_chip = round(rho_cnt_chip, 2), rho_cnt_tip = round(rho_cnt_tip, 2))], 10)) }
REOF
export HM_FLANK HM_BINSIZE GENE_BODIES
HM_SHORT_LABELS="$(IFS='|'; echo "${HM_SHORT[*]}")"; HM_COLOR_LIST="$(IFS='|'; echo "${HM_COLORS[*]}")"
export HM_SHORT_LABELS HM_COLOR_LIST
Rscript "$SCR/07_figures.R" 2>&1 | tee "$OUT_DIR/07_run.log"
[[ "${PIPESTATUS[0]}" == "0" ]] || { echo "ERROR: R step failed (see $OUT_DIR/07_run.log)" >&2; exit 1; }

# ─── PART 5: optional vertical deepTools heatmap (previous Panel A design) ─────
# The Panel A figure (horizontal heatmap + lines) is drawn by the R step above.
LIM="$DAT/heatmap_column_limits.tsv"
ZMIN=$(awk -F'\t' 'NR>1{printf "%s ", $2}' "$LIM"); ZMAX=$(awk -F'\t' 'NR>1{printf "%s ", $3}' "$LIM")
echo "  heatmap colour limits  zMin: ${ZMIN}| zMax: ${ZMAX}"
if [[ "$DEEPTOOLS_HEATMAP" == "1" ]]; then
  NPC=$(wc -l < "$PC_BED"); NGB=$(wc -l < "$GB_HM")
  for EXT in pdf png; do
    # shellcheck disable=SC2086
    plotHeatmap -m "$HM_MAT" -o "$FIG/A_heatmap_GC_sorted_polycomb_genebody_deeptools.${EXT}" \
      --whatToShow "heatmap and colorbar" \
      --sortRegions descend --sortUsing mean --sortUsingSamples 1 \
      --colorList "${HM_COLORS[@]}" --zMin $ZMIN --zMax $ZMAX \
      --samplesLabel "${HM_SHORT[@]}" \
      --regionsLabel "Polycomb-repressed (n=${NPC})" "Active gene body (n=${NGB})" \
      --refPointLabel "bin centre" --xAxisLabel "" \
      --heatmapHeight "$HEATMAP_HEIGHT_CM" --heatmapWidth "$HEATMAP_WIDTH_CM" \
      --plotTitle "HCT116 H3K27me3: 3 kb bins sorted by GC content" \
      --dpi 300 >"$DAT/plotHeatmap_${EXT}.log" 2>&1 \
      || echo "  WARNING: plotHeatmap (${EXT}) failed -- see $DAT/plotHeatmap_${EXT}.log" >&2
  done
fi

echo "════════════════════════════════════════════════════════════"
echo " Panel A  $FIG/A_heatmap_GC_sorted_polycomb_genebody.pdf   (K, BPP and scales: $TAB/A_heatmap_summary.txt)"
if [[ "$DEEPTOOLS_HEATMAP" == "1" ]]; then echo "          $FIG/A_heatmap_GC_sorted_polycomb_genebody_deeptools.pdf (previous design)"; fi
echo " Panel B  $FIG/B_raw_log2ratio_vs_GC_by_EZH2_quintile.pdf   (tables: $TAB/B_*.tsv)"
echo " Panel C  $TAB/C_browser_candidate_loci.tsv   (ranked loci; ucsc_position = window +/- ${UCSC_PAD} bp)"
echo " Captions $OUT_DIR/figure_captions.md"
echo "════════════════════════════════════════════════════════════"
