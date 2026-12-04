#!/usr/bin/env bash
# =============================================================================
# 08_peak_overlap_venn_ChIPvsTIPvsCnTvsCnR.sh
#
# HCT116 H3K27me3 peak sets from four methods (ChIP-seq rep1, CUT&Tag, CUT&RUN,
# TIP-seq), each compared one-to-one with ChIP-seq in area-proportional Venn
# diagrams that show, for every region, the NUMBER of peaks and their MEDIAN GC.
#
#   PART 1  MACS2 peak calling, settings identical to
#           peaks_based/04_peak_overlap_validation.sh (= the optimum settings of
#           Abbasova et al. 2025): no input control, local lambda off
#           (--nolambda), q < 1e-5, duplicates already removed upstream
#           (--keep-dup all); H3K27me3 = the same settings plus --broad
#           (--broad-cutoff 0.1, the MACS2 default). ChIP-seq is read as -f BAM
#           with --nomodel --extsize 200 (single-end); CUT&Tag, CUT&RUN and
#           TIP-seq as -f BAMPE (true fragment ends). Peaks are cleaned as in 04:
#           main chromosomes only, overlapping/bookended peaks merged, ENCODE
#           blacklist removed.
#   PART 2  GC content of every peak (mean of the gc5Base bigWig over the peak,
#           bigWigAverageOverBed).
#   PART 3  One-to-one overlap with ChIP-seq (CUT&Tag vs ChIP-seq, CUT&RUN vs
#           ChIP-seq, TIP-seq vs ChIP-seq). The two peak sets are pooled and
#           merged; every merged region is "ChIP-seq only", "shared" (contains
#           peaks of both; >= 1 bp overlap) or "<method> only". This gives one
#           number per Venn region, so the circles can be drawn to scale. The
#           GC of a shared region is the GC of the merged region. The one-sided
#           recoveries (% of ChIP-seq peaks overlapping a method peak and vice
#           versa, counted on the original peaks) are written under each Venn.
#   PART 4  Figure: three area-proportional two-circle Venns on ONE common scale
#           (the ChIP-seq circle is the same size in every panel). Each region
#           shows its count and median GC; each circle's label shows its total
#           peak count and median GC. VENN_SCALE=count (default) scales by
#           number of regions; VENN_SCALE=bp scales by genome coverage instead
#           (useful if one method fragments broad domains into many small peaks).
#   PART 5  Genome browser: bigBed per peak set, bigBed per comparison coloured
#           by overlap status, copied to WEB_DIR, plus UCSC custom-track text
#           (library signal tracks from the master tables + peaks + status).
#
# Environment: peak_calling_analysis (macs2 2.2.9.1, bedtools, R ggplot2/dplyr/
#   readr) PLUS two UCSC utilities (bedToBigBed, bigWigAverageOverBed), either
#   installed into it (conda-forge must stay ahead of bioconda):
#     mamba install -n peak_calling_analysis --override-channels -c conda-forge -c bioconda \
#           ucsc-bedtobigbed=482 ucsc-bigwigaverageoverbed=482
#   or kept in a separate small env and found through UCSC_BIN:
#     mamba create -n ucsc_tools --override-channels -c conda-forge -c bioconda ucsc-bedtobigbed=482 ucsc-bigwigaverageoverbed=482
#     UCSC_BIN=$(conda run -n ucsc_tools sh -c 'dirname $(command -v bedToBigBed)') bash 08_...sh
# Usage: conda activate peak_calling_analysis; bash 08_peak_overlap_venn_ChIPvsTIPvsCnTvsCnR.sh
#   MACS2 output is cached: a peak set is re-called only when its BAM or the MACS2
#   arguments change (<file>.signature). FORCE=1 re-calls everything.
# =============================================================================
set -euo pipefail
export LC_ALL=C

# ─── CONFIG ───────────────────────────────────────────────────────────────────
BASE="${BASE:-$HOME/gpfs/2026_modolo_et_al}"
export OUT_DIR="${OUT_DIR:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/ChIPvsCnTvsTIPvsCnR_HCT116/peak_overlap}"

# Libraries: identified by their raw bigWig (same files as script 07); the BAM,
# read type and UCSC track text come from the master-table row of that bigWig.
BW_CHIP="${BW_CHIP:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16/alignment/bigwig/chip_H3K27me3_SRR4235762_HCT116_ID755_BER1_raw.bw}"
BW_CNT="${BW_CNT:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16/alignment/bigwig/CnT_H3K27me3_SRR16963158_HCT116_ID512_CNT1_raw.bw}"
BW_TIP="${BW_TIP:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16/alignment/bigwig/CnT_H3K27me3_SRR16963159_HCT116_ID512_TIP1_rmT7dup_raw.bw}"
BW_CNR="${BW_CNR:-/gpfs/data01/gorenlab/emodolo/2026_modolo_et_al/CUTnRUN_HCT116_analysis/output_full_11-25/alignment/bigwig/CnR_H3K27me3_SRR34306251_HCT116_ID505_NEI1_raw.bw}"
MASTER_HCT="${MASTER_HCT:-$HOME/gpfs/2026_modolo_et_al/cnt_vs_TIP-seq_HCT116_analysis/output_full_11-16/summary/Master_Sample_Metrics.tsv}"   # ChIP-seq, CUT&Tag, TIP-seq
MASTER_CNR="${MASTER_CNR:-$HOME/gpfs/2026_modolo_et_al/CUTnRUN_HCT116_analysis/output_full_11-25/summary/Master_Sample_Metrics.tsv}"          # CUT&RUN

BLACKLIST="${BLACKLIST:-$HOME/gpfs/genomes/bedfiles/hg38-blacklist.v2.bed}"
CHROM_SIZES="${CHROM_SIZES:-$HOME/gpfs/Homer/data/genomes/hg38/chrom.sizes}"
GC_BW="${GC_BW:-${BASE}/reference_datasets/GC_content/output/bigwigs/hg38_gc5Base.bw}"

# MACS2 (identical to 04_peak_overlap_validation.sh)
PEAK_MODE="${PEAK_MODE:-broad}"   # H3K27me3 = broad
GSIZE="${GSIZE:-hs}"              # MACS2 -g (effective genome size)
CHIP_NARROW_ARGS="-f BAM -g $GSIZE -q 1e-5 --nolambda --keep-dup all --nomodel --extsize 200"
CHIP_BROAD_ARGS="$CHIP_NARROW_ARGS --broad --broad-cutoff 0.1"
PE_NARROW_ARGS="-f BAMPE -g $GSIZE -q 1e-5 --nolambda --keep-dup all --nomodel"
PE_BROAD_ARGS="$PE_NARROW_ARGS --broad --broad-cutoff 0.1"
MACS2_PARALLEL="${MACS2_PARALLEL:-1}"   # 1 = call the four libraries at the same time

# Venn
export VENN_SCALE="${VENN_SCALE:-count}"   # count | bp

# Genome browser
WEB_DIR="${WEB_DIR:-/homer_data/www/html/emodolo/modolo_et_al_2026/ChIPvsCnTvsTIPvsCnR_HCT116/peaks}"
WEB_URL="${WEB_URL:-http://homer.ucsd.edu/emodolo/modolo_et_al_2026/ChIPvsCnTvsTIPvsCnR_HCT116/peaks}"
UCSC_POSITION="${UCSC_POSITION:-chr2:175800000-176600000}"   # HOXD cluster
FORCE="${FORCE:-0}"
UCSC_BIN="${UCSC_BIN:-}"   # optional folder holding bedToBigBed + bigWigAverageOverBed (e.g. the bin/ of a separate ucsc_tools env); empty = take them from PATH
BEDTOBIGBED="${UCSC_BIN:+${UCSC_BIN%/}/}bedToBigBed"; BWAOB="${UCSC_BIN:+${UCSC_BIN%/}/}bigWigAverageOverBed"

PK="${OUT_DIR}/peaks"; export OVL="${OUT_DIR}/overlap"; export FIG="${OUT_DIR}/figures"; export TAB="${OUT_DIR}/tables"
TRK="${OUT_DIR}/tracks"; SCR="${OUT_DIR}/scripts"; TMP="${OUT_DIR}/_tmp"
[[ "$FORCE" == "1" ]] && rm -rf -- "$PK" "$OVL" "$TRK"
mkdir -p "$PK" "$OVL" "$FIG" "$TAB" "$TRK" "$SCR" "$TMP"

echo "════════════════════════════════════════════════════════════"
echo " 08  HCT116 H3K27me3 peak overlap (MACS2 ${PEAK_MODE}): each method vs ChIP-seq  ->  ${OUT_DIR}"
echo "════════════════════════════════════════════════════════════"
miss=0
for t in macs2 bedtools "$BEDTOBIGBED" "$BWAOB" Rscript awk; do
  command -v "$t" >/dev/null || { echo "ERROR: missing tool $t" >&2; miss=1; }
done
if [[ $miss -eq 1 ]]; then
  echo "  UCSC tools: mamba install -n peak_calling_analysis --override-channels -c conda-forge -c bioconda ucsc-bedtobigbed=482 ucsc-bigwigaverageoverbed=482" >&2
  echo "          or: put them in a separate env and set UCSC_BIN=<that env>/bin (see the script header)" >&2; exit 1
fi
for f in "$MASTER_HCT" "$MASTER_CNR" "$BLACKLIST" "$CHROM_SIZES" "$GC_BW" "$BW_CHIP" "$BW_CNT" "$BW_TIP" "$BW_CNR"; do
  [[ -s "$f" ]] || { echo "ERROR: missing file $f" >&2; exit 1; }
done

# ─── master-table lookups (as script 07) ──────────────────────────────────────
# Row = the one whose location_final_bigwig has the same file name as the bigWig;
# fallback = first row whose location_final_bam contains the bigWig's SRR accession.
master_field() {   # master, bigwig, column name -> value (CSV quoting removed)
  local srr; srr=$(basename "$2" | grep -oE 'SRR[0-9]+' | head -n 1 || true)
  awk -F'\t' -v bw="$(basename "$2")" -v srr="$srr" -v want="$3" '
    function cl(x) { gsub(/\r/, "", x); if (x ~ /^".*"$/) { x = substr(x, 2, length(x) - 2); gsub(/""/, "\"", x) }; return x }
    NR == 1 { for (i = 1; i <= NF; i++) { h = cl($i); if (h == "location_final_bigwig") cb = i; if (h == "location_final_bam") cm = i; if (h == want) cw = i }; next }
    cw == "" { exit }
    { n = split(cl($cb), p, "/"); if (p[n] == bw) { hit = cl($cw); found = 1; exit }
      if (alt == "" && srr != "" && index(cl($cm), srr) > 0) alt = cl($cw) }
    END { if (found) print hit; else if (alt != "") print alt }' "$1"
}

METHODS=(chip cnt cnr tip)
METHOD_NAMES=("ChIP-seq" "CUT&Tag" "CUT&RUN" "TIP-seq")
METHOD_RGB=("57,54,255" "255,59,59" "224,138,0" "29,120,116")
METHOD_BW=("$BW_CHIP" "$BW_CNT" "$BW_CNR" "$BW_TIP")
METHOD_MASTER=("$MASTER_HCT" "$MASTER_HCT" "$MASTER_CNR" "$MASTER_HCT")
METHOD_BAM=(); METHOD_ENDS=(); METHOD_LABEL=(); METHOD_TRACK=()
for i in "${!METHODS[@]}"; do
  bam=$(master_field "${METHOD_MASTER[$i]}" "${METHOD_BW[$i]}" location_final_bam)
  ends=$(master_field "${METHOD_MASTER[$i]}" "${METHOD_BW[$i]}" read_ends)
  lab=$(master_field "${METHOD_MASTER[$i]}" "${METHOD_BW[$i]}" plot_label)
  trk=$(master_field "${METHOD_MASTER[$i]}" "${METHOD_BW[$i]}" ucsc_genome_browser_track_text)
  [[ -n "$bam" && -s "$bam" ]] || { echo "ERROR: no BAM for $(basename "${METHOD_BW[$i]}") in ${METHOD_MASTER[$i]} (got '${bam}')" >&2; exit 1; }
  METHOD_BAM+=("$bam"); METHOD_ENDS+=("$ends"); METHOD_LABEL+=("$lab"); METHOD_TRACK+=("$trk")
  printf '  %-9s %-45s %s (%s)\n' "${METHOD_NAMES[$i]}" "$lab" "$(basename "$bam")" "$ends"
done
case "${METHOD_BAM[3]}" in *rmT7dup*) ;; *) echo "  WARNING: TIP-seq BAM is not the T7-deduplicated file: ${METHOD_BAM[3]}" >&2 ;; esac

file_sig() { local x; for x in "$@"; do printf '%s\t%s\n' "$x" "$(stat -c '%s %Y' "$x" 2>/dev/null || stat -f '%z %m' "$x")"; done; }

# ─── PART 1: MACS2 + cleanup (= script 04) ────────────────────────────────────
BL_CLEAN="$TMP/blacklist_clean.bed"
cut -f1-3 "$BLACKLIST" | tr -d '\r' | awk -F'\t' '$1 ~ /^chr([0-9]+|[XY])$/' | sort -k1,1 -k2,2n | bedtools merge -i - > "$BL_CLEAN"
clean_peaks() {   # raw peak file, method key, out bed4 (named peaks)
  cut -f1-3 "$1" | tr -d '\r' \
    | awk -F'\t' 'BEGIN{OFS="\t"} $1 ~ /^chr([0-9]+|[XY])$/ && $2 ~ /^[0-9]+$/ && $3 > $2' \
    | sort -k1,1 -k2,2n | bedtools merge -i - \
    | bedtools intersect -a - -b "$BL_CLEAN" -v \
    | awk -v m="$2" 'BEGIN{OFS="\t"} {print $1, $2, $3, m "_peak" NR}' > "$3"
}
[[ "$PEAK_MODE" == "broad" ]] && EXT="broadPeak" || EXT="narrowPeak"
echo "--- MACS2 (${PEAK_MODE}) ---"
pids=(); todo=()
for i in "${!METHODS[@]}"; do
  m="${METHODS[$i]}"
  if [[ "$m" == "chip" || "${METHOD_ENDS[$i]}" != "Paired" ]]; then
    [[ "$PEAK_MODE" == "broad" ]] && args="$CHIP_BROAD_ARGS" || args="$CHIP_NARROW_ARGS"
    [[ "$m" != "chip" ]] && echo "  WARNING: ${METHOD_NAMES[$i]} is single-end -- called with the ChIP-seq (-f BAM --extsize 200) settings" >&2
  else
    [[ "$PEAK_MODE" == "broad" ]] && args="$PE_BROAD_ARGS" || args="$PE_NARROW_ARGS"
  fi
  OUT="$PK/${m}_peaks.bed"
  SIG=$(printf 'macs2 callpeak %s\n' "$args"; file_sig "${METHOD_BAM[$i]}" "$BLACKLIST")
  printf '%s\n' "$args" > "$PK/${m}_macs2_args.txt"
  if [[ -s "$OUT" && -s "$OUT.signature" && "$(cat "$OUT.signature")" == "$SIG" ]]; then echo "  cached: ${METHOD_NAMES[$i]} ($(wc -l < "$OUT") peaks)"; continue; fi
  echo "  ${METHOD_NAMES[$i]}: macs2 callpeak $args"
  rm -f "$OUT.signature"
  # shellcheck disable=SC2086
  ( macs2 callpeak -t "${METHOD_BAM[$i]}" -n "${m}_macs2" $args --outdir "$PK" > "$PK/${m}_macs2.log" 2>&1 \
      && [[ -s "$PK/${m}_macs2_peaks.${EXT}" ]] \
      && clean_peaks "$PK/${m}_macs2_peaks.${EXT}" "$m" "$OUT" \
      && printf '%s\n' "$SIG" > "$OUT.signature" ) &
  pid=$!
  if [[ "$MACS2_PARALLEL" == "1" ]]; then pids+=("$pid"); todo+=("$m")
  else wait "$pid" || { echo "ERROR: MACS2 failed for $m -- see $PK/${m}_macs2.log" >&2; exit 1; }; fi
done
for k in "${!pids[@]}"; do
  wait "${pids[$k]}" || { echo "ERROR: MACS2 failed for ${todo[$k]} -- see $PK/${todo[$k]}_macs2.log" >&2; exit 1; }
done
for m in "${METHODS[@]}"; do [[ -s "$PK/${m}_peaks.bed" ]] || { echo "ERROR: no peaks for $m" >&2; exit 1; }; done

# ─── PART 2: GC per peak ──────────────────────────────────────────────────────
gc_of() {   # bed4 (unique names), out tsv: name <tab> mean GC over covered bases
  "$BWAOB" "$GC_BW" <(cut -f1-4 "$1") "$TMP/bwaob.tab" >/dev/null 2>&1 \
    || { echo "ERROR: bigWigAverageOverBed failed on $1" >&2; exit 1; }
  awk -F'\t' 'BEGIN{OFS="\t"; print "name", "gc"} {print $1, $6}' "$TMP/bwaob.tab" > "$2"
}
for m in "${METHODS[@]}"; do gc_of "$PK/${m}_peaks.bed" "$PK/${m}_peaks.gc.tsv"; done

# ─── PART 3: one-to-one overlap with ChIP-seq ─────────────────────────────────
printf 'cmp\tA\tB\tn_A\tn_B\tn_A_overlapping_B\tn_B_overlapping_A\n' > "$OVL/one_sided_recovery.tsv"
for i in 1 2 3; do
  m="${METHODS[$i]}"; cmp="${m}_vs_chip"; A="$PK/chip_peaks.bed"; B="$PK/${m}_peaks.bed"
  # pooled + merged regions; status from which sets contributed
  { awk 'BEGIN{OFS="\t"} {print $1, $2, $3, "A"}' "$A"; awk 'BEGIN{OFS="\t"} {print $1, $2, $3, "B"}' "$B"; } \
    | sort -k1,1 -k2,2n | bedtools merge -i - -c 4 -o distinct \
    | awk -v c="$cmp" 'BEGIN{OFS="\t"} { s = ($4 ~ /A/ && $4 ~ /B/) ? "shared" : (($4 ~ /A/) ? "chip_only" : "other_only"); print $1, $2, $3, c "_r" NR, s }' \
    > "$OVL/${cmp}_regions.bed"
  gc_of "$OVL/${cmp}_regions.bed" "$OVL/${cmp}_regions.gc.tsv"
  nAB=$(bedtools intersect -a "$A" -b "$B" -u | wc -l); nBA=$(bedtools intersect -a "$B" -b "$A" -u | wc -l)
  printf '%s\tchip\t%s\t%d\t%d\t%d\t%d\n' "$cmp" "$m" "$(wc -l < "$A")" "$(wc -l < "$B")" "$nAB" "$nBA" >> "$OVL/one_sided_recovery.tsv"
done

# ─── PART 4: R -- summary tables, Venn figure, captions ──────────────────────
cat > "$SCR/08_venn.R" <<'REOF'
suppressPackageStartupMessages({ library(dplyr); library(readr); library(ggplot2) })
E <- function(k, d = "") { v <- Sys.getenv(k); if (nzchar(v)) v else d }
OUT <- E("OUT_DIR"); PK <- file.path(OUT, "peaks"); OVL <- E("OVL"); FIG <- E("FIG"); TAB <- E("TAB")
SCALE <- E("VENN_SCALE", "count")
NAMES <- c(chip = "ChIP-seq", cnt = "CUT&Tag", cnr = "CUT&RUN", tip = "TIP-seq")
COL <- c(chip = "#3936ff", cnt = "#ff3b3b", cnr = "#E08A00", tip = "#1D7874")
rb <- function(f, cols) read_tsv(f, col_names = cols, col_types = cols(.default = "c"), progress = FALSE)
fn <- function(x) format(x, big.mark = ",", trim = TRUE)

# ---- per-method peak sets ----
peaks <- bind_rows(lapply(names(NAMES), function(m) {
  b <- rb(file.path(PK, paste0(m, "_peaks.bed")), c("chr", "start", "end", "name"))
  g <- read_tsv(file.path(PK, paste0(m, "_peaks.gc.tsv")), col_types = "cd", progress = FALSE)
  b %>% mutate(start = as.numeric(start), end = as.numeric(end), width = end - start, method = m) %>% left_join(g, by = "name")
}))
write_tsv(peaks, file.path(TAB, "peaks_all_methods_with_GC.tsv.gz"))
PS <- peaks %>% group_by(method) %>% summarise(n_peaks = n(), total_Mb = sum(width) / 1e6, median_width_bp = median(width),
                                               median_gc = median(gc, na.rm = TRUE), .groups = "drop") %>%
  mutate(method_name = NAMES[method]) %>% arrange(match(method, names(NAMES)))
write_tsv(PS, file.path(TAB, "peak_set_summary.tsv"))

# ---- one-to-one regions ----
rec <- read_tsv(file.path(OVL, "one_sided_recovery.tsv"), col_types = "cccdddd", progress = FALSE) %>%
  mutate(pct_A_in_B = 100 * n_A_overlapping_B / n_A, pct_B_in_A = 100 * n_B_overlapping_A / n_B)
CMP <- rec$cmp
RG <- bind_rows(lapply(CMP, function(k) {
  r <- rb(file.path(OVL, paste0(k, "_regions.bed")), c("chr", "start", "end", "name", "status"))
  g <- read_tsv(file.path(OVL, paste0(k, "_regions.gc.tsv")), col_types = "cd", progress = FALSE)
  r %>% mutate(width = as.numeric(end) - as.numeric(start), cmp = k) %>% left_join(g, by = "name")
}))
VS <- RG %>% group_by(cmp, status) %>% summarise(n = n(), Mb = sum(width) / 1e6, median_gc = median(gc, na.rm = TRUE), .groups = "drop") %>%
  left_join(rec %>% select(cmp, B), by = "cmp") %>% mutate(method = B)
write_tsv(VS %>% select(cmp, method, status, n, Mb, median_gc), file.path(TAB, "venn_regions_count_Mb_medianGC.tsv"))
write_tsv(rec, file.path(TAB, "one_sided_recovery.tsv"))
# Wilcoxon: GC of ChIP-only vs other-only vs shared regions (for the caption)
WT <- bind_rows(lapply(CMP, function(k) {
  d <- RG %>% filter(cmp == k); g <- function(s) d$gc[d$status == s]
  pr <- list(c("chip_only", "other_only"), c("chip_only", "shared"), c("other_only", "shared"))
  bind_rows(lapply(pr, function(p) if (length(g(p[1])) >= 5 && length(g(p[2])) >= 5)
    tibble(cmp = k, group1 = p[1], group2 = p[2], median1 = median(g(p[1]), na.rm = TRUE), median2 = median(g(p[2]), na.rm = TRUE),
           wilcox_p = suppressWarnings(wilcox.test(g(p[1]), g(p[2]))$p.value))))
}))
if (nrow(WT)) WT <- WT %>% mutate(p_BH = p.adjust(wilcox_p, "BH"))
write_tsv(WT, file.path(TAB, "venn_regions_GC_wilcoxon.tsv"))

# ---- area-proportional two-circle Venn on one common scale ----
lens <- function(d, r1, r2) {
  if (d >= r1 + r2) return(0); if (d <= abs(r1 - r2)) return(pi * min(r1, r2)^2)
  a1 <- acos((d^2 + r1^2 - r2^2) / (2 * d * r1)); a2 <- acos((d^2 + r2^2 - r1^2) / (2 * d * r2))
  r1^2 * a1 + r2^2 * a2 - 0.5 * sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
}
dist_for <- function(r1, r2, S) {
  if (S <= 0) return(r1 + r2 + 0.04 * max(r1, r2))
  if (S >= pi * min(r1, r2)^2 * 0.9999) return(abs(r1 - r2))
  uniroot(function(d) lens(d, r1, r2) - S, c(abs(r1 - r2) + 1e-9, r1 + r2 - 1e-9), tol = 1e-9)$root
}
val <- function(k, s) { x <- VS %>% filter(cmp == k, status == s); if (!nrow(x)) 0 else if (SCALE == "bp") x$Mb else x$n }
GEO <- bind_rows(lapply(CMP, function(k) {
  a_only <- val(k, "chip_only"); b_only <- val(k, "other_only"); sh <- val(k, "shared")
  rA <- sqrt((a_only + sh) / pi); rB <- sqrt((b_only + sh) / pi)
  tibble(cmp = k, rA = rA, rB = rB, d = dist_for(rA, rB, sh))
}))
RMAX <- max(c(GEO$rA, GEO$rB)); XL <- c(-max(GEO$rA), max(GEO$d + GEO$rB)) + c(-0.25, 0.25) * RMAX
YL <- c(-1.55, 1.5) * RMAX
circ <- function(x0, r, n = 240) { t <- seq(0, 2 * pi, length.out = n); data.frame(x = x0 + r * cos(t), y = r * sin(t)) }
lab_of <- function(k, s) {
  x <- VS %>% filter(cmp == k, status == s)
  if (!nrow(x)) return("0")
  paste0(fn(x$n), if (SCALE == "bp") sprintf(" (%.1f Mb)", x$Mb) else "", "\nGC ", sprintf("%.1f%%", x$median_gc))
}
panels <- lapply(seq_along(CMP), function(i) {
  k <- CMP[i]; g <- GEO[GEO$cmp == k, ]; m <- rec$B[rec$cmp == k]
  xA <- 0; xB <- g$d; rA <- g$rA; rB <- g$rB
  # x span of each region along the centre line; labels sit at the middle of each span
  sp <- list(chip_only = c(xA - rA, min(xB - rB, xA + rA)), shared = c(max(xA - rA, xB - rB), min(xA + rA, xB + rB)),
             other_only = c(max(xA + rA, xB - rB), xB + rB))
  if (xB - rB < xA - rA) sp$chip_only <- c(xA - rA, xA - rA)          # B encloses A
  if (xB + rB <= xA + rA) sp$other_only <- c(xB + rB, xB + rB)        # A encloses B
  L <- bind_rows(lapply(names(sp), function(s) {
    w <- diff(sp[[s]]); inside <- w > 0.45 * RMAX
    tibble(status = s, x = mean(sp[[s]]), w = w, inside = inside, label = lab_of(k, s))
  }))
  # narrow regions: label below the circles with a leader line, spread left -> right
  out <- which(!L$inside); L$xl <- L$x
  if (length(out) > 1) { L$xl[out] <- L$x[out] + c(-0.2, 0, 0.2)[match(L$status[out], c("chip_only", "shared", "other_only"))] * RMAX }
  L <- L %>% mutate(y = ifelse(inside, 0, -max(rA, rB) - 0.2 * RMAX))
  pa <- PS %>% filter(method == "chip"); pb <- PS %>% filter(method == m); r <- rec %>% filter(cmp == k)
  ttl_a <- sprintf("ChIP-seq\n%s peaks, GC %.1f%%", fn(pa$n_peaks), pa$median_gc)
  ttl_b <- sprintf("%s\n%s peaks, GC %.1f%%", NAMES[m], fn(pb$n_peaks), pb$median_gc)
  cap <- sprintf("%.0f%% of ChIP-seq peaks overlap a %s peak\n%.0f%% of %s peaks overlap a ChIP-seq peak", r$pct_A_in_B, NAMES[m], r$pct_B_in_A, NAMES[m])
  ggplot() +
    geom_polygon(data = circ(xA, rA), aes(x, y), fill = COL["chip"], alpha = 0.30, colour = COL["chip"], linewidth = 0.6) +
    geom_polygon(data = circ(xB, rB), aes(x, y), fill = COL[m], alpha = 0.30, colour = COL[m], linewidth = 0.6) +
    geom_segment(data = L %>% filter(!inside), aes(x = x, xend = xl, y = 0, yend = y + 0.03 * RMAX), linewidth = 0.3, colour = "grey30") +
    geom_text(data = L %>% mutate(vj = ifelse(inside, 0.5, 1)), aes(xl, y, label = label, vjust = vj), size = 2.7, lineheight = 0.9) +
    annotate("text", x = XL[1], y = max(rA, rB) + 0.1 * RMAX, label = ttl_a, hjust = 0, vjust = 0, size = 2.9, colour = COL["chip"], fontface = "bold", lineheight = 0.9) +
    annotate("text", x = XL[2], y = max(rA, rB) + 0.1 * RMAX, label = ttl_b, hjust = 1, vjust = 0, size = 2.9, colour = COL[m], fontface = "bold", lineheight = 0.9) +
    annotate("text", x = mean(XL), y = YL[1], label = cap, size = 2.5, colour = "grey25", vjust = 0, lineheight = 0.9) +
    coord_fixed(xlim = XL, ylim = YL, clip = "off") + theme_void() +
    labs(title = sprintf("%s vs ChIP-seq", NAMES[m])) + theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10))
})
ncmp <- length(panels)
sub_txt <- sprintf("Circles to scale (%s), common scale across panels. Numbers: %s and median GC content of the regions in each part of the diagram.",
                   if (SCALE == "bp") "genome coverage" else "number of merged regions", if (SCALE == "bp") "regions (Mb)" else "number of regions")
p <- NULL
if (requireNamespace("patchwork", quietly = TRUE)) {
  p <- patchwork::wrap_plots(panels, nrow = 1) +
    patchwork::plot_annotation(title = "HCT116 H3K27me3 MACS2 broad peaks: each method vs ChIP-seq (rep1)", subtitle = sub_txt)
}
for (ext in c("pdf", "png")) {
  f <- file.path(FIG, paste0("peak_overlap_venn_vs_ChIP.", ext))
  if (!is.null(p)) ggsave(f, p, width = 4.2 * ncmp, height = 4.6, dpi = 300) else {
    if (ext == "pdf") pdf(f, width = 4.2 * ncmp, height = 4.6) else png(f, width = 4.2 * ncmp, height = 4.6, units = "in", res = 300)
    grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, ncmp)))
    for (i in seq_len(ncmp)) print(panels[[i]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = i))
    dev.off()
  }
}

# ---- captions ----
one <- function(k) {
  m <- rec$B[rec$cmp == k]; v <- function(s, f) { x <- VS %>% filter(cmp == k, status == s); if (nrow(x)) x[[f]] else NA }
  w <- WT %>% filter(cmp == k, group1 == "chip_only", group2 == "other_only")
  pt <- if (nrow(w)) { pp <- w$p_BH; if (pp < 1e-16) "p < 1e-16" else sprintf("p = %s", format(signif(pp, 2))) } else "p = NA"
  sprintf("%s vs ChIP-seq: %s shared regions (median GC %.1f%%), %s ChIP-seq-only (%.1f%%) and %s %s-only (%.1f%%; ChIP-only vs %s-only, Wilcoxon BH %s); %.0f%% of ChIP-seq peaks overlap a %s peak and %.0f%% of %s peaks overlap a ChIP-seq peak",
          NAMES[m], fn(v("shared", "n")), v("shared", "median_gc"), fn(v("chip_only", "n")), v("chip_only", "median_gc"),
          fn(v("other_only", "n")), NAMES[m], v("other_only", "median_gc"), NAMES[m], pt,
          rec$pct_A_in_B[rec$cmp == k], NAMES[m], rec$pct_B_in_A[rec$cmp == k], NAMES[m])
}
cap <- c("**Peak overlap between H3K27me3 profiling methods and the GC content of shared and method-specific peaks (HCT116).**",
  sprintf("H3K27me3 peaks were called with MACS2 (broad mode; no input control, local lambda disabled, q < 1e-5; optimum settings of Abbasova et al. 2025) on ChIP-seq (replicate 1; %s peaks, median GC %.1f%%), CUT&Tag (%s; %.1f%%), CUT&RUN (%s; %.1f%%) and TIP-seq (%s; %.1f%%). Peaks on non-canonical chromosomes or in ENCODE blacklist regions were removed. Each method was compared with ChIP-seq: the two peak sets were pooled and merged, and each merged region was classified as shared (contains peaks from both methods, >= 1 bp overlap) or specific to one method. Circle and overlap areas are proportional to the %s on one common scale. Numbers give the %s and the median GC content of the regions in each part. %s.",
          fn(PS$n_peaks[PS$method == "chip"]), PS$median_gc[PS$method == "chip"], fn(PS$n_peaks[PS$method == "cnt"]), PS$median_gc[PS$method == "cnt"],
          fn(PS$n_peaks[PS$method == "cnr"]), PS$median_gc[PS$method == "cnr"], fn(PS$n_peaks[PS$method == "tip"]), PS$median_gc[PS$method == "tip"],
          if (SCALE == "bp") "genome coverage" else "number of regions", if (SCALE == "bp") "number of regions (with coverage)" else "number of regions",
          paste(vapply(CMP, one, ""), collapse = ". ")))
writeLines(cap, file.path(OUT, "figure_caption_peak_overlap.md"))
cat("\n== peak sets ==\n"); print(as.data.frame(PS %>% mutate(across(where(is.numeric), ~ round(.x, 2)))))
cat("\n== Venn regions ==\n"); print(as.data.frame(VS %>% select(cmp, status, n, Mb, median_gc) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))))
cat("\n== one-sided recovery (%) ==\n"); print(as.data.frame(rec %>% select(cmp, pct_A_in_B, pct_B_in_A) %>% mutate(across(where(is.numeric), ~ round(.x, 1)))))
REOF
Rscript "$SCR/08_venn.R" 2>&1 | tee "$OUT_DIR/08_run.log"
[[ "${PIPESTATUS[0]}" == "0" ]] || { echo "ERROR: R step failed (see $OUT_DIR/08_run.log)" >&2; exit 1; }

# ─── PART 5: bigBeds + UCSC track text ────────────────────────────────────────
echo "--- bigBed tracks ---"
for i in "${!METHODS[@]}"; do
  m="${METHODS[$i]}"
  awk -v c="${METHOD_RGB[$i]}" 'BEGIN{OFS="\t"} {print $1, $2, $3, $4, 0, ".", $2, $3, c}' "$PK/${m}_peaks.bed" | sort -k1,1 -k2,2n > "$TMP/${m}.bed9"
  "$BEDTOBIGBED" -type=bed9 "$TMP/${m}.bed9" "$CHROM_SIZES" "$TRK/HCT116_H3K27me3_${m}_MACS2_${PEAK_MODE}_peaks.bb" \
    || { echo "ERROR: bedToBigBed failed for $m" >&2; exit 1; }
done
SHARED_RGB="110,110,110"
for i in 1 2 3; do
  m="${METHODS[$i]}"; cmp="${m}_vs_chip"
  awk -v a="${METHOD_RGB[0]}" -v b="${METHOD_RGB[$i]}" -v s="$SHARED_RGB" 'BEGIN{OFS="\t"}
      { c = ($5 == "shared") ? s : (($5 == "chip_only") ? a : b); print $1, $2, $3, $5, 0, ".", $2, $3, c }' "$OVL/${cmp}_regions.bed" \
    | sort -k1,1 -k2,2n > "$TMP/${cmp}.bed9"
  "$BEDTOBIGBED" -type=bed9 "$TMP/${cmp}.bed9" "$CHROM_SIZES" "$TRK/HCT116_H3K27me3_${cmp}_overlap_status.bb" \
    || { echo "ERROR: bedToBigBed failed for $cmp" >&2; exit 1; }
done
TXT="$OUT_DIR/UCSC_tracks_HCT116_H3K27me3_peaks.txt"
{
  echo "browser position ${UCSC_POSITION}"
  echo "browser full gc5BaseBw"
  for i in "${!METHODS[@]}"; do
    m="${METHODS[$i]}"; nm="${METHOD_NAMES[$i]}"
    if [[ -n "${METHOD_TRACK[$i]}" && "${METHOD_TRACK[$i]}" != "NA" ]]; then echo "${METHOD_TRACK[$i]}"
    else echo "# no ucsc_genome_browser_track_text for ${nm} (${METHOD_LABEL[$i]}) in its master table"; fi
    echo "track type=bigBed name=\"${nm} peaks\" description=\"HCT116 H3K27me3 ${nm} MACS2 ${PEAK_MODE} peaks (q<1e-5, --nolambda; $(wc -l < "$PK/${m}_peaks.bed") peaks)\" bigDataUrl=${WEB_URL}/HCT116_H3K27me3_${m}_MACS2_${PEAK_MODE}_peaks.bb visibility=dense itemRgb=\"On\""
    if [[ "$m" != "chip" ]]; then
      echo "track type=bigBed name=\"${nm} vs ChIP-seq\" description=\"${nm} vs ChIP-seq merged peak regions: blue = ChIP-seq only, grey = shared, colour = ${nm} only\" bigDataUrl=${WEB_URL}/HCT116_H3K27me3_${m}_vs_chip_overlap_status.bb visibility=dense itemRgb=\"On\""
    fi
  done
} > "$TXT"
if [[ -n "$WEB_DIR" ]] && mkdir -p "$WEB_DIR" 2>/dev/null && [[ -w "$WEB_DIR" ]]; then
  cp "$TRK"/*.bb "$WEB_DIR"/ && echo "  bigBeds copied to $WEB_DIR"
else
  echo "  NOTE: copy $TRK/*.bb to the folder served at $WEB_URL before pasting the track text" >&2
fi

echo "════════════════════════════════════════════════════════════"
echo " Venn     $FIG/peak_overlap_venn_vs_ChIP.pdf"
echo " Tables   $TAB/peak_set_summary.tsv, venn_regions_count_Mb_medianGC.tsv, one_sided_recovery.tsv, venn_regions_GC_wilcoxon.tsv"
echo " Caption  $OUT_DIR/figure_caption_peak_overlap.md"
echo " UCSC     paste $TXT into the UCSC custom-track box (hg38)"
echo "════════════════════════════════════════════════════════════"
