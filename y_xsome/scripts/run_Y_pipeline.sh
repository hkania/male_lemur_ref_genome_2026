#!/usr/bin/env bash
# Characterize the genes on a new Y assembly.
#   1. Human Y proteins (GENCODE: every protein-coding chrY gene, each labelled PAR / edge / nonPAR
#      by its human chrY coordinates) -> miniprot -> your Y.
#   2. Your X aligned to your Y (minimap2) to find PAR candidates = high-identity blocks; blocks
#      that continue each other are merged into one putative PAR region. The X annotation names
#      the genes inside the blocks.
#   3. Human-Y orthologs on your Y, each labelled by where it lies on your Y:
#        PAR_block  inside an aligned PAR block
#        PAR_gap    inside the merged PAR region but between blocks
#        non_PAR    elsewhere
#      and cross-tabulated against the human PAR class, so you can compare the human PAR genes
#      with the genes found in your own PAR.
# No gene names are hardcoded: every gene comes from GENCODE or from your own annotation.
# Needs: minimap2, miniprot, python3.   Usage: bash run_Y_pipeline.sh
# Also writes $OUT/methods_provenance.txt (versions, input checksums, commands) for your Methods.
set -euo pipefail

# ------------------------- edit these -------------------------
MYY="HopsII_chrY.fa"                    # your Y assembly
MYX="X_chromosome_Inina.fa"                                # your X assembly (required)
MY_GTF="GCF_040939455.1_M.murinus_Inina_mat1.0_genomic.gtf.gz" # optional: annotation of your X (.gtf/.gtf.gz); names the genes inside PAR candidates
GENCODE_GTF="gencode.v50.annotation.gtf.gz"
GENCODE_PC="gencode.v50.pc_translations.fa.gz"
HUMAN_PAR_REGIONS="10001-2781479 56887903-57217415"   # human PAR1 and PAR2 on chrY, GRCh38 (Ensembl); change if your GENCODE is another build
THREADS=8
OUT=Y_results
MM_PRESET=asm20                       # minimap2 preset: asm5 (<~5% divergence), asm10, asm20 (<~20%)
MIN_BLOCK=1000                        # DNA blocks shorter than this many aligned bases are not reported
PAR_MIN_IDENTITY=0.97                 # PAR candidate: block identity at least this
PAR_MIN_BLOCK=10000                   # PAR candidate: block at least this many aligned bases
PAR_MERGE_GAP=1000000                 # merge PAR candidates (same strand, colinear) separated by at most this many bases on both chromosomes
CHECKSUMS=1                           # 1 = md5 of every input file in the log (slow for big files), 0 = skip
# --------------------------------------------------------------

if [[ -z "$MYX" ]]; then echo "Set MYX (your X assembly fasta) at the top of this script." >&2; exit 1; fi

# stop early if an assembly file is missing or has no sequence (e.g. a header line only)
for f in "$MYY" "$MYX"; do
  if [[ ! -s "$f" ]]; then echo "Missing or empty file: $f" >&2; exit 1; fi
  if [[ "$(zcat -f "$f" | awk '!/^>/{n+=length($0)} END{print n+0}')" -eq 0 ]]; then
    echo "No sequence in $f (header line only?). Check the file before running." >&2; exit 1
  fi
done

mkdir -p "$OUT"
HERE="$(cd "$(dirname "$0")" && pwd)"
LOG="$OUT/methods_provenance.txt"

# ---------------------- provenance helpers ----------------------
log() { echo "$*" >> "$LOG"; }

md5_of() {
  if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1
  elif command -v md5 >/dev/null 2>&1; then md5 -q "$1"
  else echo "n/a"; fi
}

record_file() {   # record_file LABEL PATH
  local label="$1" path="$2"
  [[ -z "$path" ]] && return 0
  if [[ ! -e "$path" ]]; then log "$label: $path (NOT FOUND)"; return 0; fi
  log "$label: $(readlink -f "$path")"
  log "    size_bytes: $(stat -c %s "$path" 2>/dev/null || stat -f %z "$path" 2>/dev/null || echo n/a)"
  log "    modified:   $(date -r "$path" '+%Y-%m-%d %H:%M:%S' 2>/dev/null || echo n/a)"
  if [[ "$CHECKSUMS" == 1 ]]; then log "    md5:        $(md5_of "$path")"; fi
}

record_header() { # first comment lines of an annotation, where release info lives
  log "$1 header lines:"
  { zcat -f "$2" | head -n 15 | grep '^#' | sed 's/^/    /' >> "$LOG"; } || true
}

tool_version() {
  if command -v "$1" >/dev/null 2>&1; then { "$1" --version 2>&1 | head -n 1; } || true
  else echo "not found"; fi
}

count_seqs() { grep -c '^>' "$1" || true; }

GENCODE_DESC="$( { zcat -f "$GENCODE_GTF" | head -n 20 | grep -m1 '^##description' | sed 's/^##description: *//'; } || true )"
GENCODE_DATE="$( { zcat -f "$GENCODE_GTF" | head -n 20 | grep -m1 '^##date' | sed 's/^##date: *//'; } || true )"
[[ -z "$GENCODE_DESC" ]] && GENCODE_DESC="release not found in GTF header (see file name: $(basename "$GENCODE_GTF"))"

read -ra PAR_ARR <<< "$HUMAN_PAR_REGIONS"

: > "$LOG"
log "Y characterization: provenance log"
log "Run started:   $(date '+%Y-%m-%d %H:%M:%S %Z')"
log "Host / user:   $(hostname) / ${USER:-n/a}"
log "Conda env:     ${CONDA_DEFAULT_ENV:-n/a}"
log "Working dir:   $(pwd)"
log ""
log "== Tool versions =="
log "minimap2:  $(tool_version minimap2)"
log "miniprot:  $(tool_version miniprot)"
log "python3:   $(python3 --version 2>&1)"
log ""
log "== Reference annotation (human) =="
log "GENCODE description: $GENCODE_DESC"
log "GENCODE date:        ${GENCODE_DATE:-n/a}"
record_file "GENCODE annotation GTF" "$GENCODE_GTF"
record_file "GENCODE protein translations" "$GENCODE_PC"
log ""
log "== Your assemblies and annotation =="
record_file "Y assembly" "$MYY"
record_file "X assembly" "$MYX"
record_file "X annotation" "$MY_GTF"
if [[ -n "$MY_GTF" ]]; then record_header "X annotation" "$MY_GTF"; fi
log ""
log "== Pipeline scripts =="
record_file "run_Y_pipeline.sh" "$HERE/run_Y_pipeline.sh"
record_file "make_queries.py" "$HERE/make_queries.py"
record_file "summarize_Y_vs_X.py" "$HERE/summarize_Y_vs_X.py"
record_file "summarize_miniprot.py" "$HERE/summarize_miniprot.py"
log ""
log "== Parameters =="
log "THREADS=$THREADS  MM_PRESET=$MM_PRESET  MIN_BLOCK=$MIN_BLOCK"
log "PAR candidate: primary alignment with identity >= $PAR_MIN_IDENTITY and >= $PAR_MIN_BLOCK aligned bases"
log "Merged PAR region: candidates on the same strand, colinear on both chromosomes, gaps <= $PAR_MERGE_GAP bp on both"
log "Human PAR regions on chrY (GRCh38): $HUMAN_PAR_REGIONS"
log "Human PAR class of each query gene: PAR if >=50% of the gene span lies in those regions (or GENCODE tags it PAR);"
log "                                    edge if it overlaps them by <50%; nonPAR otherwise"
log "Protein per gene: longest isoform"
log "Ortholog status: intact = >=90% of the protein aligned, no frameshift/internal stop; partial = 50-90%;"
log "                 fragment = <50%; disrupted = frameshift or internal stop; not_detected = no hit"
log "Region on your Y: PAR_block if >=50% of the best hit span lies inside an aligned PAR block;"
log "                  PAR_gap if not, but >=50% lies inside the merged PAR region; non_PAR otherwise"
log ""
log "== Steps run =="

# ------------- 1-2. human Y proteins -> miniprot -> your Y -------------
echo "== 1. Human protein-coding chrY genes (PAR labelled by coordinates) =="
python3 "$HERE/make_queries.py" "$GENCODE_GTF" "$GENCODE_PC" "$OUT/human_Y.faa" \
  --par-regions ${PAR_ARR[@]+"${PAR_ARR[@]}"} | tee -a "$LOG"
N_HUMAN=$(count_seqs "$OUT/human_Y.faa")
log "Step 1: $N_HUMAN human protein-coding chrY genes -> $OUT/human_Y.faa"

echo "== 2. miniprot: human Y proteins -> your Y =="
miniprot -t"$THREADS" --gff "$MYY" "$OUT/human_Y.faa" > "$OUT/human_Y_on_Y.gff"
log "Step 2: miniprot -t$THREADS --gff $MYY $OUT/human_Y.faa > $OUT/human_Y_on_Y.gff"

# ------------- 3-4. your X -> your Y: PAR candidates -------------
echo "== 3. minimap2: your Y against your X =="
minimap2 -cx "$MM_PRESET" -t"$THREADS" "$MYX" "$MYY" > "$OUT/Y_vs_X.paf"
log "Step 3: minimap2 -cx $MM_PRESET -t$THREADS $MYX $MYY > $OUT/Y_vs_X.paf   ($(wc -l < "$OUT/Y_vs_X.paf") alignment records)"

echo "== 4. PAR candidates from the alignment =="
GTF_ARG=()
if [[ -n "$MY_GTF" ]]; then GTF_ARG=(--gtf "$MY_GTF"); fi
log "Step 4: summarize_Y_vs_X.py -> $OUT/Y_vs_X_blocks.tsv, $OUT/PAR_candidates.bed, $OUT/PAR_region_merged.bed"
log ""
log "== DNA-level result (Y vs X) =="
python3 "$HERE/summarize_Y_vs_X.py" --paf "$OUT/Y_vs_X.paf" --out "$OUT/Y_vs_X_blocks.tsv" \
  --par-bed "$OUT/PAR_candidates.bed" --par-merged-bed "$OUT/PAR_region_merged.bed" \
  --min-block "$MIN_BLOCK" --par-min-identity "$PAR_MIN_IDENTITY" --par-min-block "$PAR_MIN_BLOCK" \
  --par-merge-gap "$PAR_MERGE_GAP" ${GTF_ARG[@]+"${GTF_ARG[@]}"} | tee -a "$LOG"
log ""

# ------------- 5. orthologs, labelled by region on your Y -------------
echo "== 5. Human-Y orthologs on your Y, labelled by region =="
log "Step 5: summarize_miniprot.py -> $OUT/Y_human_orthologs.tsv"
log ""
log "== Human-Y orthologs on your Y =="
python3 "$HERE/summarize_miniprot.py" --queries "$OUT/human_Y.faa" --y "$OUT/human_Y_on_Y.gff" \
  --par-bed "$OUT/PAR_candidates.bed" --par-merged-bed "$OUT/PAR_region_merged.bed" \
  --out "$OUT/Y_human_orthologs.tsv" | tee -a "$LOG"

# subsets of the table (columns found by name)
subset() {  # subset OUT_FILE 'awk condition using c["col"]'
  awk -F'\t' "NR==1{for(i=1;i<=NF;i++)c[\$i]=i; print; next} $2" "$OUT/Y_human_orthologs.tsv" > "$1"
  echo $(( $(wc -l < "$1") - 1 ))
}
N_IN=$(subset "$OUT/Y_human_orthologs_in_PAR_region.tsv" '$c["status"]!="not_detected" && ($c["region"]=="PAR_block" || $c["region"]=="PAR_gap")')
N_OUT=$(subset "$OUT/Y_human_orthologs_outside_PAR.tsv" '$c["status"]!="not_detected" && $c["region"]=="non_PAR"')
N_HPAR=$(subset "$OUT/human_PAR_genes_on_Y.tsv" '$c["human_PAR"]=="PAR" || $c["human_PAR"]=="edge"')
log "Step 6: detected orthologs inside your PAR region (blocks + gaps): $N_IN -> $OUT/Y_human_orthologs_in_PAR_region.tsv"
log "        detected orthologs outside it:                              $N_OUT -> $OUT/Y_human_orthologs_outside_PAR.tsv"
log "        human PAR / edge genes (all, including not detected):       $N_HPAR -> $OUT/human_PAR_genes_on_Y.tsv"
log ""
log "Run finished:  $(date '+%Y-%m-%d %H:%M:%S %Z')"

echo "Done."
echo "  All human-Y genes:                    $OUT/Y_human_orthologs.tsv"
echo "  ... inside your PAR region:           $OUT/Y_human_orthologs_in_PAR_region.tsv ($N_IN genes)"
echo "  ... outside it:                       $OUT/Y_human_orthologs_outside_PAR.tsv ($N_OUT genes)"
echo "  Human PAR genes and where they fell:  $OUT/human_PAR_genes_on_Y.tsv ($N_HPAR genes)"
echo "  Y vs X blocks:                        $OUT/Y_vs_X_blocks.tsv"
echo "  PAR blocks / merged region (BED):     $OUT/PAR_candidates.bed, $OUT/PAR_region_merged.bed"
echo "  Provenance:                           $LOG"
