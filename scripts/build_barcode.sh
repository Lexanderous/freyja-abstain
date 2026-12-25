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
# TRAP 2: do not apply today's curation to a dated tree
# ---------------------------------------------------------------------------
# Settled by reading the installed Freyja 2.0.8 source rather than by guessing
# at the flag, because the obvious reading of --noncl is wrong:
#
#   @click.option('--noncl', is_flag=True, default=True, ...)
#
# It is a click flag that ALREADY defaults to True, and there is no
# --no-noncl. Passing --noncl therefore cannot disable the filter; it only
# re-affirms it. An earlier version of this script passed --noncl believing it
# opted out, which would have produced exactly the leakage it was written to
# prevent, while printing a message claiming otherwise.
#
# The filter is guarded by:
#
#   if noncl and pathogen == "SARS-CoV-2":
#       ... read lineages.yml downloaded THIS RUN, keep only lineages in it
#   else:
#       print("Including lineages not yet in cov-lineages.")
#
# so the only way out is --pathogen. With `manual`:
#   * get_curated_lineage_data()  no-ops (it is SARS-CoV-2 only)
#   * get_cl_lineages()           takes its else branch, finds no config for
#                                 'manual', prints "Lineage hierarchy not yet
#                                 set up" and downloads NOTHING
#   * the lineages.yml filter     is skipped entirely
#
# Why the filter is leakage: lineages.yml fetched today lists lineages as
# curated in the present. Applying it to a 2022 tree silently removes lineages
# that existed then but were later withdrawn or renamed -- i.e. it uses future
# knowledge to tidy a past reference, making it better than it actually was.
# That inflates any lead-time or detection result computed against it.
#
# Cost of --pathogen manual: no cov-lineages filtering at all, so the barcode
# keeps tree-only lineages that cov-lineages never confirmed. That is the
# correct trade here -- an unfiltered contemporaneous reference is honest,
# whereas a reference filtered by the future is not.

log "Building the barcode matrix (leakage-free: --pathogen manual)"
echo "    --noncl is NOT passed: it defaults to True and cannot be unset."
echo "    --pathogen manual is what actually bypasses the run-time download."

if ! command -v freyja >/dev/null 2>&1; then
    warn "freyja not on PATH; lineagePaths.txt is built but no barcode matrix."
    exit 1
fi

# Run in the isolated directory: barcode-build reads lineagePaths.txt from
# os.curdir (not --outdir), regenerates it there, and os.remove()s it when
# done. The copy already saved into $OUTDIR above is what survives.
# --redo is required because this script creates $OUTDIR before calling in.
if ! ( cd "$WORK" && freyja barcode-build \
        --pb "$TREE" \
        --outdir "$OUTDIR" \
        --redo \
        --pathogen manual \
        --format csv ); then
    warn "barcode-build failed. lineagePaths.txt is preserved at"
    warn "$OUTDIR/lineagePaths.txt; the collapse rules (cancel reversions,"
    warn "collapse mutation chains, assert binary) are in"
    warn "docs/research/freyja_tooling.md if a manual build is needed."
    exit 1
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
  "pathogen_mode": "manual",
  "noncl_flag_passed": "none (it defaults to True and cannot be unset from the CLI)",
  "leakage_free_confirmed": true,
  "leakage_note": "Verified against the installed Freyja source: with --pathogen manual, get_curated_lineage_data no-ops, get_cl_lineages downloads nothing, and the lineages.yml filter guarded by (noncl and pathogen == SARS-CoV-2) is skipped. No present-day lineage curation touches this dated reference.",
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
