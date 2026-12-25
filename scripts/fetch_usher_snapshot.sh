#!/usr/bin/env bash
# Fetch a DATED UShER mutation-annotated tree.
#
#   bash scripts/fetch_usher_snapshot.sh 2022-06-01 [outdir]
#
# Why dated, and why this matters more than it looks:
#
# Evaluating "could the method have flagged this lineage before it was
# designated?" is only meaningful against a reference that existed at the time.
# Using today's tree to analyse a 2022 sample silently answers a different and
# much easier question, because today's tree already contains the lineage being
# "discovered". That is the single most likely way to accidentally fake a good
# result in this project, and nothing downstream will reveal it.
#
# Verified about the archive:
#   * hierarchy is YYYY/MM/DD/ under the UShER_SARS-CoV-2 directory
#   * earliest snapshot 2021-05-25, latest checked 2026-12-23
#   * public-YYYY-MM-DD.all.masked.pb.gz is the ONE filename stable across the
#     whole range; other names come and go
#   * size grows from ~13 MB (2021) to ~178 MB (2026)
#   * MISSING DAYS ARE REAL. 2021/05/13 returns 404. A missing day is not an
#     error in your code.

set -euo pipefail

BASE="https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2"
REQUESTED="${1:?usage: fetch_usher_snapshot.sh YYYY-MM-DD [outdir]}"
OUTDIR="${2:-data/usher}"
MAX_WALKBACK="${MAX_WALKBACK:-7}"

log()  { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m[warn] %s\033[0m\n' "$*" >&2; }
die()  { printf '\033[1;31m[fail] %s\033[0m\n' "$*" >&2; exit 1; }

date -d "$REQUESTED" >/dev/null 2>&1 || die "not a valid date: $REQUESTED"

EARLIEST="2021-05-25"
if [[ "$(date -d "$REQUESTED" +%s)" -lt "$(date -d "$EARLIEST" +%s)" ]]; then
    die "no UShER snapshots before $EARLIEST (asked for $REQUESTED).
       For earlier windows there is no dated public tree, so a leakage-free
       reference cannot be built. Pick a later cutoff."
fi

mkdir -p "$OUTDIR"

# ---------------------------------------------------------------------------
# Walk back from the requested date until a snapshot exists.
# ---------------------------------------------------------------------------
# The ACTUAL date found is what gets recorded, never the requested one. If a
# run silently used a tree from three days later than it claimed, every lead
# time computed from it would be wrong by three days.
found=""
for i in $(seq 0 "$MAX_WALKBACK"); do
    d="$(date -d "$REQUESTED - $i day" +%Y-%m-%d)"
    y="${d:0:4}"; m="${d:5:2}"; dd="${d:8:2}"
    url="$BASE/$y/$m/$dd/public-$d.all.masked.pb.gz"

    if curl -fsIL --max-time 30 "$url" >/dev/null 2>&1; then
        found="$d"
        found_url="$url"
        [ "$i" -gt 0 ] && warn "no snapshot on $REQUESTED; walked back $i day(s) to $d"
        break
    fi
    printf '    no snapshot on %s\n' "$d"
done

[ -n "$found" ] || die "no snapshot within $MAX_WALKBACK days before $REQUESTED.
       Missing days are normal; raise MAX_WALKBACK or pick another date."

TARGET="$OUTDIR/public-$found.all.masked.pb.gz"

if [ -s "$TARGET" ]; then
    log "Already have $TARGET -- skipping download"
else
    log "Downloading snapshot $found"
    remote_size="$(curl -fsIL "$found_url" | awk 'BEGIN{IGNORECASE=1} /^content-length:/ {v=$2} END{gsub(/\r/,"",v); print v}')"
    [ -n "$remote_size" ] && printf '    remote size: %s MB\n' "$((remote_size / 1024 / 1024))"

    # -C - resumes a partial download rather than restarting a 178 MB transfer.
    curl -fL --retry 3 --retry-delay 5 -C - -o "$TARGET.part" "$found_url"
    mv "$TARGET.part" "$TARGET"
fi

# ---------------------------------------------------------------------------
# Provenance
# ---------------------------------------------------------------------------
# Written next to the tree, because a .pb.gz carries no internal record of
# which day it represents and the filename alone is trivially renamed.
SHA="$(sha256sum "$TARGET" | cut -d' ' -f1)"
SIZE="$(stat -c %s "$TARGET")"

cat > "$OUTDIR/public-$found.provenance.json" <<JSON
{
  "requested_date": "$REQUESTED",
  "actual_snapshot_date": "$found",
  "walked_back_days": $(( ($(date -d "$REQUESTED" +%s) - $(date -d "$found" +%s)) / 86400 )),
  "url": "$found_url",
  "sha256": "$SHA",
  "bytes": $SIZE,
  "fetched_at": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
JSON

log "Done"
printf '    tree:       %s\n' "$TARGET"
printf '    snapshot:   %s' "$found"
[ "$found" != "$REQUESTED" ] && printf '  (NOT the requested %s -- use this date in every downstream label)' "$REQUESTED"
printf '\n    sha256:     %s\n' "${SHA:0:16}..."
printf '    provenance: %s\n' "$OUTDIR/public-$found.provenance.json"
echo
echo "    Next: bash scripts/build_barcode.sh $found"
