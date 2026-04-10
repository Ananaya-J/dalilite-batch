#!/usr/bin/env bash
set -euo pipefail
#
# batch_dali_parallel.sh
# ======================
# Import all PDBs, then run 36×10 pairwise DaliLite alignments
# using N parallel workers (each in its own work directory to
# avoid temp file collisions from fort.*, dccp, etc.)
#
# Usage:
#   bash batch_dali_parallel.sh [NUM_CORES]
#   bash batch_dali_parallel.sh 4

CORES=${1:-4}
DALI_BIN="$HOME/DaliLite.v5/bin"
QUERY_DIR="$HOME/snakedali_run/queries"
TARGET_DIR="$HOME/snakedali_run/targets"
WORK_DIR="$HOME/snakedali_run/work"
CSV_OUT="$HOME/snakedali_run/dali_results.csv"

mkdir -p "$WORK_DIR/DAT"
cd "$WORK_DIR"

# ── 1. Target ID mapping (manual, must be unique 4-char) ───────────────────
declare -A TARGET_IDS
TARGET_IDS=(
    ["1rtd_RT_chain_A.pdb"]="1rtd"
    ["4MH8_RT_chain_A.pdb"]="4MH8"
    ["6ar1_RT_chain_A.pdb"]="6ar1"
    ["7v9u_RT_chain_A.pdb"]="7v9u"
    ["8ygj_RT_chain_E.pdb"]="8ygj"
    ["PE2_RT.pdb"]="PE2r"
    ["PEmax_RT.pdb"]="PEmx"
    ["PEmax_deltaRNaseH_RT.pdb"]="PEdR"
    ["Tf1-RT.pdb"]="Tf1r"
    ["TGIRT_III_GsI_IIC_RT.pdb"]="TGRT"
)

# Reverse map: short_id -> filename (without .pdb)
declare -A TID_TO_FILE
for fname in "${!TARGET_IDS[@]}"; do
    sid="${TARGET_IDS[$fname]}"
    TID_TO_FILE["$sid"]="$(basename "$fname" .pdb)"
done

# ── 2. Import targets ──────────────────────────────────────────────────────
echo "=== Importing targets ==="
for fname in "${!TARGET_IDS[@]}"; do
    id="${TARGET_IDS[$fname]}"
    pdb="$TARGET_DIR/$fname"
    [ ! -f "$pdb" ] && echo "  WARNING: $pdb not found" && continue
    if ls ./DAT/${id}*.dat 1>/dev/null 2>&1; then
        echo "  $id already imported"
    else
        echo "  Importing $id <- $fname"
        "$DALI_BIN/import.pl" --pdbfile "$pdb" --pdbid "$id" --dat ./DAT 2>&1 | tail -1
    fi
done

# ── 3. Import queries ──────────────────────────────────────────────────────
echo ""
echo "=== Importing queries ==="
declare -A QID_TO_FILE
for pdb in "$QUERY_DIR"/*.pdb; do
    fname=$(basename "$pdb" .pdb)
    id="${fname: -4}"
    QID_TO_FILE["$id"]="$fname"
    if ls ./DAT/${id}*.dat 1>/dev/null 2>&1; then
        echo "  $id already imported"
    else
        echo "  Importing $id <- $fname"
        "$DALI_BIN/import.pl" --pdbfile "$pdb" --pdbid "$id" --dat ./DAT 2>&1 | tail -1
    fi
done

echo ""
echo "DAT files: $(ls ./DAT/*.dat 2>/dev/null | wc -l)"

# ── 4. Detect chain suffixes from DAT files ────────────────────────────────
get_chain_id() {
    local short_id=$1
    local datfile=$(ls ./DAT/${short_id}*.dat 2>/dev/null | head -1)
    [ -z "$datfile" ] && echo "" && return
    basename "$datfile" .dat
}

# ── 5. Build job list ──────────────────────────────────────────────────────
JOBFILE="$WORK_DIR/dali_jobs.txt"
> "$JOBFILE"

# Build job list
for pdb in "$QUERY_DIR"/*.pdb; do
    fname=$(basename "$pdb" .pdb)
    qid="${fname: -4}"
    q_chain=$(get_chain_id "$qid")
    [ -z "$q_chain" ] && echo "WARNING: no DAT for $qid" && continue

    for tid in "${!TID_TO_FILE[@]}"; do
        t_chain=$(get_chain_id "$tid")
        [ -z "$t_chain" ] && continue
        echo "${qid}|${q_chain}|${tid}|${t_chain}|${fname}|${TID_TO_FILE[$tid]}" >> "$JOBFILE"
    done
done

TOTAL=$(wc -l < "$JOBFILE")
echo "Total jobs: $TOTAL"
echo "Workers: $CORES"
echo ""

# ── 6. Worker function ─────────────────────────────────────────────────────
# Each worker gets its own temp directory but shares the DAT directory
run_one_pair() {
    local line=$1
    local worker_id=$2
    local dat_dir="$WORK_DIR/DAT"

    IFS='|' read -r qid q_chain tid t_chain q_file t_file <<< "$line"

    # Each worker uses its own temp dir
    local tmpdir="$WORK_DIR/tmp_worker_${worker_id}"
    mkdir -p "$tmpdir"
    cd "$tmpdir"

    # Clean any leftover temp files
    rm -f *.txt *.html *.dccp wolf_output dalicon_input dp_input filter_input input2.list SOAP WOLF fort.* 2>/dev/null

    # Run DaliLite
    "$DALI_BIN/dali.pl" \
        --cd1 "$q_chain" --cd2 "$t_chain" \
        --dat1 "$dat_dir" --dat2 "$dat_dir" \
        --outfmt summary \
        --clean > /dev/null 2>&1 || true

    # Parse result
    local result="NA,NA,NA,NA,NA"
    if [ -f "${q_chain}.txt" ]; then
        local rline=$(grep "^   1:" "${q_chain}.txt" 2>/dev/null | head -1 || true)
        if [ -n "$rline" ]; then
            local z=$(echo "$rline" | awk '{print $3}')
            local rmsd=$(echo "$rline" | awk '{print $4}')
            local lali=$(echo "$rline" | awk '{print $5}')
            local nres=$(echo "$rline" | awk '{print $6}')
            local pctid=$(echo "$rline" | awk '{print $7}')
            result="$z,$rmsd,$lali,$nres,$pctid"
        fi
    fi

    echo "$q_file,$q_chain,$t_file,$t_chain,$result"

    # Cleanup
    rm -f *.txt *.html *.dccp wolf_output dalicon_input dp_input filter_input input2.list SOAP WOLF fort.* 2>/dev/null
}
export -f run_one_pair
export WORK_DIR DALI_BIN

# ── 7. Run in parallel ─────────────────────────────────────────────────────
echo "=== Running $TOTAL alignments with $CORES workers ==="
echo "query_file,query_id,target_file,target_id,z_score,rmsd,lali,nres,pct_id" > "$CSV_OUT"

# Use a FIFO-based job pool
FIFO="$WORK_DIR/.job_fifo"
rm -f "$FIFO"
mkfifo "$FIFO"
exec 3<>"$FIFO"

# Seed the pool with CORES tokens
for ((i=0; i<CORES; i++)); do
    echo "$i" >&3
done

COUNT=0
while IFS= read -r line; do
    # Wait for a free worker slot
    read -r worker_id <&3

    COUNT=$((COUNT + 1))
    echo "  [$COUNT/$TOTAL] $(echo "$line" | cut -d'|' -f2) vs $(echo "$line" | cut -d'|' -f4)"

    (
        result=$(run_one_pair "$line" "$worker_id")
        # Thread-safe append with flock
        flock 200
        echo "$result" >> "$CSV_OUT"
        flock -u 200
        # Return token
        echo "$worker_id" >&3
    ) 200>"$WORK_DIR/.csv_lock" &

done < "$JOBFILE"

# Wait for all background jobs
wait
exec 3>&-
rm -f "$FIFO" "$WORK_DIR/.csv_lock"

# Clean up worker dirs
rm -rf "$WORK_DIR"/tmp_worker_* 2>/dev/null

echo ""
echo "=== COMPLETE ==="
echo "Results: $CSV_OUT"
NRESULTS=$(($(wc -l < "$CSV_OUT") - 1))
echo "Pairs computed: $NRESULTS / $TOTAL"

# Quick summary
echo ""
echo "=== Top Z-scores per target ==="
tail -n +2 "$CSV_OUT" | sort -t',' -k5 -rn | head -20
