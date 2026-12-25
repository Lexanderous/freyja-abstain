#!/usr/bin/env bash
# Build a lineage barcode from a DATED UShER tree, without leaking future
# curation into it.
#
#   bash scripts/build_barcode.sh 2022-06-01 [treedir] [outdir]
#
# Two traps are handled here. Both were found by reading Freyja's source, and
# neither produces an error message when it bites.
#
# TRAP 1 -- lineagePaths.txt is written to the process working directory, NOT
# to --outdir. Two dated builds running in the same directory therefore clobber
# each other's intermediate file, and the loser silently gets the winner's
# lineage paths. Every build below runs in its own temporary directory.
#
# TRAP 2 -- Freyja's barcode build filters "non-classical" lineages against a
# lineages.yml that it downloads AT RUN TIME. Building a 2022-dated barcode
# today therefore applies 2026 curation decisions to a 2022 reference, which is
# exactly the future knowledge the dated-snapshot protocol exists to exclude.
# The filter has to be disabled, or fed a historical hierarchy snapshot from
# Freyja-data/history_lineage_hierarchy/.
#
# Verified invocation (verbatim from Freyja's updates.py):
#     matUtils extract -i {tree_path} -C lineagePaths.txt
# The .pb.gz is passed in COMPRESSED; do not gunzip it first.

set -euo pipefail

DATE="${1:?usage: build_barcode.sh YYYY-MM-DD [treedir] [outdir]}"
TREEDIR="${2:-data/usher}"
OUTDIR="${3:-data/barcodes/$DATE}"
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

log()  { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m[warn] %s\033[0m\n' "$*" >&2; }
die()  { printf '\033[1;31m[fail] %s\033[0m\n' "$*" >&2; exit 1; }

TREE="$TREEDIR/public-$DATE.all.masked.pb.gz"
[ -s "$TREE" ] || die "no tree at $TREE
       Fetch it first: bash scripts/fetch_usher_snapshot.sh $DATE"

command -v matUtils >/dev/null 2>&1 || die "matUtils not on PATH -- activate the conda env"

mkdir -p "$OUTDIR"
OUTDIR="$(cd "$OUTDIR" && pwd)"
TREE="$(cd "$(dirname "$TREE")" && pwd)/$(basename "$TREE")"

# ---------------------------------------------------------------------------
# TRAP 1: isolate the working directory
# ---------------------------------------------------------------------------
WORK="$(mktemp -d -t wwabstain-barcode-XXXXXX)"
cleanup() { rm -rf "$WORK"; }
trap cleanup EXIT

log "Extracting lineage paths for $DATE"
echo "    tree:  $TREE"
echo "    cwd:   $WORK  (isolated, so parallel dated builds cannot collide)"

( cd "$WORK" && matUtils extract -i "$TREE" -C lineagePaths.txt )

[ -s "$WORK/lineagePaths.txt" ] || die "matUtils produced no lineagePaths.txt"
N_LINEAGES="$(( $(wc -l < "$WORK/lineagePaths.txt") - 1 ))"
echo "    lineages in tree: $N_LINEAGES"
cp "$WORK/lineagePaths.txt" "$OUTDIR/lineagePaths.txt"

# ---------------------------------------------------------------------------
# TRAP 2: refuse to apply today's curation to a dated tree
# ---------------------------------------------------------------------------
log "Checking how this Freyja build handles non-classical lineage filtering"

NONCL_FLAG=""
if command -v freyja >/dev/null 2>&1; then
    HELP="$(freyja barcode-build --help 2>&1 || true)"
    echo "$HELP" | sed 's/^/      /' | head -n 25

    if echo "$HELP" | grep -q -- '--noncl'; then
        NONCL_FLAG="--noncl"
        echo
        warn "This build has --noncl. Default behaviour filters lineages against"
        warn "a lineages.yml fetched AT RUN TIME, which would apply $(date +%Y) curation"
        warn "to a $DATE reference. Passing --noncl to opt out of that filtering."
        warn "CONFIRM the flag's polarity against 'freyja barcode-build --help'"
        warn "above before trusting any lead-time result from this barcode."
    else
        warn "No --noncl flag in this version. Either the filtering was removed or"
        warn "it was renamed. Do NOT assume the barcode is leakage-free: check"
        warn "whether this version downloads a lineage hierarchy at run time."
    fi
else
    warn "freyja not on PATH; lineagePaths.txt is built but no barcode matrix."
fi

# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------
if command -v freyja >/dev/null 2>&1; then
    log "Building the barcode matrix"
    # Run in the isolated directory too: barcode-build also drops intermediates
    # into the working directory.
    if ( cd "$WORK" && freyja barcode-build --pb "$TREE" --outdir "$OUTDIR" ${NONCL_FLAG:+$NONCL_FLAG} ); then
        :
    else
        warn "barcode-build failed with the flags above."
        warn "Fall back to a manual build from $OUTDIR/lineagePaths.txt; the"
        warn "collapse rules (cancel reversions, collapse mutation chains,"
        warn "assert binary) are described in docs/research/freyja_tooling.md."
    fi
fi

# ---------------------------------------------------------------------------
# Provenance and a structural check
# ---------------------------------------------------------------------------
BARCODE=""
for cand in "$OUTDIR/usher_barcodes.csv" "$OUTDIR/usher_barcodes.feather"; do
    [ -s "$cand" ] && BARCODE="$cand" && break
done

if [ -n "$BARCODE" ]; then
    log "Validating the barcode with this package's own loader"
    ( cd "$REPO_DIR" && python - "$BARCODE" "$DATE" <<'PY'
import sys
from wwabstain import read_barcode, validate_mutation_labels

path, as_of = sys.argv[1], sys.argv[2]
bc = read_barcode(path, as_of=as_of)
print(f"    shape:      {bc.matrix.shape[0]} mutations x {bc.matrix.shape[1]} lineages")
print(f"    as_of:      {bc.as_of}")
rep = validate_mutation_labels(bc.mutations)
print(f"    labels:     {rep['n_parsed']}/{rep['n_total']} parse as <REF><pos><ALT>")
if rep["n_unparsed"]:
    print(f"    UNPARSED:   {rep['examples_unparsed']}")
print(f"    coherence:  {bc.coherence():.4f}")
print("    NOTE: high mutual coherence means near-duplicate lineage columns,")
print("          i.e. abundances that are individually unidentifiable. Check")
print("          abundance_identifiability() before reporting per-lineage numbers.")
PY
    ) || warn "the loader rejected the barcode -- read the error above, it is informative"

    cat > "$OUTDIR/provenance.json" <<JSON
{
  "snapshot_date": "$DATE",
  "tree": "$(basename "$TREE")",
  "tree_sha256": "$(sha256sum "$TREE" | cut -d' ' -f1)",
  "barcode": "$(basename "$BARCODE")",
  "barcode_sha256": "$(sha256sum "$BARCODE" | cut -d' ' -f1)",
  "n_lineages_in_tree": $N_LINEAGES,
  "matutils_version": "$(matUtils --version 2>&1 | head -n1 | tr -d '"')",
  "freyja_version": "$(freyja --version 2>&1 | head -n1 | tr -d '"')",
  "noncl_flag_passed": "${NONCL_FLAG:-none}",
  "leakage_free_confirmed": false,
  "leakage_note": "leakage_free_confirmed is false until --noncl polarity is checked by hand against this Freyja version. Do not report lead times from this barcode until it is true.",
  "built_at": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
JSON
    log "Done"
    printf '    barcode:    %s\n' "$BARCODE"
    printf '    provenance: %s\n' "$OUTDIR/provenance.json"
else
    warn "No barcode matrix produced. lineagePaths.txt is at $OUTDIR/lineagePaths.txt"
    exit 1
fi
