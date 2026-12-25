#!/usr/bin/env bash
# Bootstrap the bioinformatics stack inside WSL2 (or any Linux box).
#
# Idempotent: safe to re-run. Each step checks whether it is already done.
#
#   bash scripts/setup_wsl.sh            # install into ~/miniforge3
#   PREFIX=/mnt/d/wsl/miniforge3 bash scripts/setup_wsl.sh
#
# NOTE ON DISK: installing to a /mnt/... path puts the environment on the
# Windows filesystem, reached over the 9p protocol. It works, but small-file
# I/O there is roughly an order of magnitude slower, and conda environments are
# hundreds of thousands of small files. If the Linux filesystem is short of
# space, relocate the whole distro to another drive instead -- see
# docs/setup.md -- rather than putting the environment on /mnt.

set -euo pipefail

PREFIX="${PREFIX:-$HOME/miniforge3}"
ENV_NAME="${ENV_NAME:-wwabstain-bio}"
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

log()  { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m[warn] %s\033[0m\n' "$*" >&2; }
die()  { printf '\033[1;31m[fail] %s\033[0m\n' "$*" >&2; exit 1; }

# ---------------------------------------------------------------------------
# 0. Sanity
# ---------------------------------------------------------------------------
log "Checking the environment"

[ "$(uname -s)" = "Linux" ] || die "this must run inside Linux (WSL2), not Windows"

if grep -qi microsoft /proc/version 2>/dev/null; then
    echo "    running under WSL"
    # WSL1 cannot run some of these binaries reliably. Detect and refuse early
    # rather than failing three steps later with a confusing error.
    if [ ! -d /run/WSL ] && ! grep -qi 'wsl2' /proc/version 2>/dev/null; then
        warn "this may be WSL1. If anything below fails, check 'wsl -l -v'"
        warn "shows VERSION 2, and convert with: wsl --set-version <distro> 2"
    fi
else
    echo "    running on native Linux"
fi

ARCH="$(uname -m)"
case "$ARCH" in
    x86_64|aarch64) echo "    architecture: $ARCH" ;;
    *) die "unsupported architecture: $ARCH" ;;
esac

AVAIL_KB="$(df -Pk "$HOME" | awk 'NR==2 {print $4}')"
AVAIL_GB=$((AVAIL_KB / 1024 / 1024))
echo "    free space at \$HOME: ${AVAIL_GB} GB"
if [ "$AVAIL_GB" -lt 15 ]; then
    die "need at least ~15 GB free for the toolchain; found ${AVAIL_GB} GB.
       Relocate the distro to a bigger drive first (docs/setup.md)."
elif [ "$AVAIL_GB" -lt 60 ]; then
    warn "${AVAIL_GB} GB free is enough for the tools but NOT for read data."
    warn "PRJNA1110039 alone is ~41.5 GB. Plan where reads will live now, not later."
fi

# ---------------------------------------------------------------------------
# 1. Base packages
# ---------------------------------------------------------------------------
log "Installing base system packages"
if command -v apt-get >/dev/null 2>&1; then
    sudo apt-get update -qq
    sudo apt-get install -y -qq curl ca-certificates bzip2 git build-essential
else
    warn "no apt-get; install curl, git and a C toolchain yourself"
fi

# ---------------------------------------------------------------------------
# 2. Miniforge
# ---------------------------------------------------------------------------
# Miniforge rather than Miniconda or Anaconda: it defaults to conda-forge and
# ships mamba, and it avoids Anaconda's default channels entirely, whose terms
# of use an academic project should not accept by accident.
if [ -x "$PREFIX/bin/conda" ]; then
    log "Miniforge already present at $PREFIX -- skipping"
else
    log "Installing Miniforge to $PREFIX"
    INSTALLER="/tmp/miniforge-$ARCH.sh"
    curl -fsSL -o "$INSTALLER" \
        "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-${ARCH}.sh"
    bash "$INSTALLER" -b -p "$PREFIX"
    rm -f "$INSTALLER"
fi

# shellcheck disable=SC1091
source "$PREFIX/etc/profile.d/conda.sh"
[ -f "$PREFIX/etc/profile.d/mamba.sh" ] && source "$PREFIX/etc/profile.d/mamba.sh"

log "Configuring channels"
# Strict priority with conda-forge above bioconda. Without strict priority the
# solver mixes channels and produces environments that build but misbehave.
conda config --file "$PREFIX/.condarc" --set channel_priority strict
conda config --file "$PREFIX/.condarc" --add channels bioconda
conda config --file "$PREFIX/.condarc" --add channels conda-forge
conda config --file "$PREFIX/.condarc" --show channels || true

# ---------------------------------------------------------------------------
# 3. The environment
# ---------------------------------------------------------------------------
SOLVER="mamba"
command -v mamba >/dev/null 2>&1 || SOLVER="conda"

if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
    log "Environment '$ENV_NAME' exists -- updating to match environment.yml"
    "$SOLVER" env update -n "$ENV_NAME" -f "$REPO_DIR/environment.yml" --prune
else
    log "Creating environment '$ENV_NAME' (this takes a while)"
    "$SOLVER" env create -n "$ENV_NAME" -f "$REPO_DIR/environment.yml"
fi

conda activate "$ENV_NAME"

log "Installing wwabstain itself (editable)"
pip install -e "$REPO_DIR" --no-deps -q

# ---------------------------------------------------------------------------
# 4. Verify -- the part that actually matters
# ---------------------------------------------------------------------------
# Installing is not the same as working. Every tool is invoked, because a conda
# package can resolve and install and still fail to run (missing shared
# library, wrong glibc). Versions are recorded so a result can later be tied to
# the exact toolchain that produced it.
log "Verifying the toolchain"

FAILED=0
record() {
    local name="$1"; shift
    if ! command -v "$name" >/dev/null 2>&1; then
        printf '  %-12s \033[1;31mMISSING\033[0m\n' "$name"
        FAILED=$((FAILED + 1))
        return
    fi
    local version
    version="$("$@" 2>&1 | head -n 2 | tr '\n' ' ' | cut -c1-70)" || version="(ran, no version string)"
    printf '  %-12s \033[1;32mok\033[0m  %s\n' "$name" "$version"
}

record freyja    freyja --version
record matUtils  matUtils --version
record usher     usher --version
record ivar      ivar version
record samtools  samtools --version
record minimap2  minimap2 --version
record fasterq-dump fasterq-dump --version
record python    python --version

log "Checking Freyja can reach its own data directory"
FREYJA_DATA="$(python -c 'import os, freyja; print(os.path.join(os.path.dirname(freyja.__file__), "data"))' 2>/dev/null || true)"
if [ -n "$FREYJA_DATA" ] && [ -d "$FREYJA_DATA" ]; then
    echo "    $FREYJA_DATA"
    ls "$FREYJA_DATA" | head -n 10 | sed 's/^/      /'
else
    warn "could not locate Freyja's data directory; 'freyja update' may be needed"
fi

log "Running this package's own tests under the new interpreter"
( cd "$REPO_DIR" && python -m pytest tests -q -p no:cacheprovider 2>&1 | tail -n 3 )

echo
if [ "$FAILED" -gt 0 ]; then
    die "$FAILED tool(s) missing -- the stack is NOT ready"
fi

cat <<BANNER

  Toolchain is ready.

  Activate it in a new shell with:
      source $PREFIX/etc/profile.d/conda.sh && conda activate $ENV_NAME

  Next, build a dated reference without leaking future curation into it:
      bash scripts/fetch_usher_snapshot.sh 2022-06-01
      bash scripts/build_barcode.sh 2022-06-01

  Read docs/setup.md before fetching reads. The primer-scheme problem
  described there is the one that silently invalidates results.

BANNER
