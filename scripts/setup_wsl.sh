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

# Disk. Under WSL, `df /` reports the sparse ext4.vhdx MAXIMUM (commonly
# ~1 TB), not the space that actually exists. The vhdx grows on demand and is
# bounded by free space on the Windows drive that holds it, so trusting `df /`
# means sailing past the real limit and discovering it mid-download. Measured
# on this machine: df / said 955 GB available while C: had 53 GB.
HOME_AVAIL_KB="$(df -Pk "$HOME" | awk 'NR==2 {print $4}')"
HOME_AVAIL_GB=$((HOME_AVAIL_KB / 1024 / 1024))
AVAIL_GB="$HOME_AVAIL_GB"
LIMIT_WHAT="\$HOME"

if grep -qi microsoft /proc/version 2>/dev/null && [ -d /mnt/c ]; then
    WIN_AVAIL_KB="$(df -Pk /mnt/c 2>/dev/null | awk 'NR==2 {print $4}')"
    if [ -n "${WIN_AVAIL_KB:-}" ]; then
        WIN_AVAIL_GB=$((WIN_AVAIL_KB / 1024 / 1024))
        echo "    df \$HOME reports : ${HOME_AVAIL_GB} GB  (vhdx maximum, not real)"
        echo "    C: actually has  : ${WIN_AVAIL_GB} GB  (the binding constraint)"
        if [ "$WIN_AVAIL_GB" -lt "$AVAIL_GB" ]; then
            AVAIL_GB="$WIN_AVAIL_GB"
            LIMIT_WHAT="the Windows drive holding the distro"
        fi
    fi
else
    echo "    free space at \$HOME: ${AVAIL_GB} GB"
fi

echo "    effective limit  : ${AVAIL_GB} GB (${LIMIT_WHAT})"
if [ "$AVAIL_GB" -lt 15 ]; then
    die "need at least ~15 GB for the toolchain; ${AVAIL_GB} GB available on ${LIMIT_WHAT}.
       Relocate the distro to a bigger drive first (docs/setup.md)."
elif [ "$AVAIL_GB" -lt 60 ]; then
    warn "${AVAIL_GB} GB is enough for the tools but NOT for read data."
    warn "PRJNA1110039 alone is ~41.5 GB. Keep reads on a roomier drive and"
    warn "point the fetch scripts there; do not let them default onto this one."
fi

# ---------------------------------------------------------------------------
# 1. Base packages
# ---------------------------------------------------------------------------
log "Checking base system packages"

MISSING_PKGS=""
for t in curl git bzip2 gcc; do
    command -v "$t" >/dev/null 2>&1 || MISSING_PKGS="$MISSING_PKGS $t"
done

if [ -z "$MISSING_PKGS" ]; then
    echo "    all present; nothing to install"
elif [ "${SKIP_APT:-0}" = "1" ]; then
    warn "missing:$MISSING_PKGS -- SKIP_APT=1, continuing anyway"
elif [ "$(id -u)" = "0" ]; then
    echo "    running as root; installing:$MISSING_PKGS"
    apt-get update -qq
    apt-get install -y -qq curl ca-certificates bzip2 git build-essential
elif sudo -n true 2>/dev/null; then
    echo "    installing via passwordless sudo:$MISSING_PKGS"
    sudo apt-get update -qq
    sudo apt-get install -y -qq curl ca-certificates bzip2 git build-essential
else
    # A fresh WSL distro whose first-run password step failed leaves the account
    # with a locked password, so sudo prompts and cannot succeed. Say so plainly
    # instead of hanging on a prompt that will never be answered.
    warn "missing:$MISSING_PKGS"
    warn "and sudo needs a password this shell cannot supply."
    warn ""
    warn "If your account password was never set (WSL first-run can fail at that"
    warn "step), set it from Windows PowerShell -- this will prompt you:"
    warn "    wsl -d <distro> -u root passwd $(whoami)"
    warn ""
    warn "Or install the packages as root, then re-run this script:"
    warn "    wsl -d <distro> -u root apt-get install -y curl ca-certificates bzip2 git build-essential"
    warn ""
    warn "Or set SKIP_APT=1 to continue without them (Miniforge may still work)."
    die "cannot install base packages"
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
# Network robustness. WSL routes DNS through a NAT proxy (nameserver
# 10.255.255.254) that drops requests under heavy concurrency. mamba 2.x
# fetches conda-forge as SHARDED repodata from prefix.dev, which means dozens
# of simultaneous lookups, and the proxy fails some of them. Observed here as a
# wall of "Could not resolve host: shards.prefix.dev" ending in
# "Subdir conda-forge/noarch not loaded!" -- while plain curl to the same hosts
# worked seconds later, i.e. transient, not blocked.
log "Setting network retry policy"
conda config --file "$PREFIX/.condarc" --set remote_max_retries 8 || true
conda config --file "$PREFIX/.condarc" --set remote_backoff_factor 3 || true
conda config --file "$PREFIX/.condarc" --set remote_connect_timeout_secs 30 || true
conda config --file "$PREFIX/.condarc" --set remote_read_timeout_secs 120 || true

env_exists() { conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; }

# Try mamba first (much faster), then fall back to conda. conda fetches classic
# repodata.json from conda.anaconda.org and does not touch prefix.dev, so it
# sidesteps the sharded-fetch failure entirely at the cost of a slower solve.
run_env_step() {
    local solver="$1" action="$2"
    if [ "$action" = "update" ]; then
        "$solver" env update -n "$ENV_NAME" -f "$REPO_DIR/environment.yml" --prune
    else
        "$solver" env create -n "$ENV_NAME" -f "$REPO_DIR/environment.yml"
    fi
}

if env_exists; then ACTION="update"; else ACTION="create"; fi
log "Environment '$ENV_NAME': $ACTION (this takes a while)"

SOLVED=0
if command -v mamba >/dev/null 2>&1; then
    echo "    attempt 1/2: mamba"
    if run_env_step mamba "$ACTION"; then
        SOLVED=1
    else
        warn "mamba failed. If the errors above mention shards.prefix.dev or"
        warn "'Subdir ... not loaded', that is the WSL DNS proxy under"
        warn "concurrency, not a broken environment.yml. Falling back to conda,"
        warn "which fetches classic repodata from conda.anaconda.org."
        # A half-written environment would make conda's create fail outright.
        if env_exists && [ "$ACTION" = "create" ]; then
            warn "removing the partial environment first"
            conda env remove -n "$ENV_NAME" -y || true
        fi
    fi
fi

if [ "$SOLVED" -eq 0 ]; then
    echo "    attempt 2/2: conda"
    if env_exists; then ACTION="update"; else ACTION="create"; fi
    run_env_step conda "$ACTION" || die "both mamba and conda failed to build the environment.
       Check network reachability from inside WSL first:
           curl -sI https://conda.anaconda.org/conda-forge/noarch/repodata.json
       If that returns 200, re-run this script; the failure was transient."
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
