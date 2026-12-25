# Setting up the bioinformatics stack

The Python half of this project runs anywhere. The bioinformatics half does
not, and the reason is worth stating once so it is not relitigated later.

## Why Linux is mandatory, not preferred

- `usher` / `matUtils`, `ivar`, `samtools` and `minimap2` have **no Windows
  conda builds**. Not "awkward on Windows" — they are not published for it.
- Freyja shells out with `subprocess.run(..., executable="/bin/bash")`, so even
  with the binaries present a Windows Python could not drive it.
- Docker Desktop is not an escape route on Windows Home: it uses the WSL2
  backend itself, so WSL2 is the dependency either way.

On this machine the hypervisor and virtualisation firmware are both enabled, so
WSL2 will work once installed.

---

## Step 1 — install WSL2 (needs Administrator, needs a reboot)

This is the only step that requires elevation, which is why it cannot be
automated from inside this session. Open **PowerShell as Administrator** and
run:

```powershell
wsl --install -d Ubuntu-24.04
```

Then reboot. On first launch Ubuntu asks for a UNIX username and password —
these are local to the distro and unrelated to the Windows account.

Confirm afterwards:

```powershell
wsl --list --verbose
```

`VERSION` must read `2`. If it reads `1`, convert it:

```powershell
wsl --set-version Ubuntu-24.04 2
```

### If the first-run password step failed

WSL's first run asks for a UNIX username and password. That password step can
fail — it did on this machine, twice in a row:

```
Sorry, passwords do not match.
passwd: Authentication token manipulation error
passwd: password unchanged
```

WSL then drops you at a working shell anyway, which makes it easy to miss. The
account is created and is in the `sudo` group, but its password is **locked**:

```bash
passwd --status <user>     # a leading "L" means locked
```

The consequence is that `sudo` prompts for a password that does not exist, so
every `sudo` command fails. Set one from Windows PowerShell — this prompts you,
and needs no existing password because it runs as root:

```powershell
wsl -d Ubuntu-24.04 -u root passwd <your-unix-username>
```

This is worth fixing even though the setup below works around it. `wsl -u root`
bypasses the problem for installs, but anything you later run interactively
that needs `sudo` will keep failing until the password exists.

### Disk: decide this now, not after downloading 40 GB

WSL stores the distro as an `ext4.vhdx` on `C:`, which has about **53 GB free**
against **109 GB on `D:`**. The toolchain alone wants ~15 GB, and
`PRJNA1110039` is ~41.5 GB of reads for one BioProject. `C:` will not hold both.

**Do not trust `df` inside WSL.** It reports the vhdx's sparse *maximum*, not
the space that exists. Measured on this machine:

```
df -h /          ->  955G available     # the vhdx maximum. Fiction.
df -h /mnt/c     ->   53G available     # the actual ceiling.
```

The vhdx grows on demand and is bounded by free space on the Windows drive
holding it, so a check against `df /` sails past the real limit and discovers it
part-way through a download. `scripts/setup_wsl.sh` now reports both numbers and
enforces the smaller one.

The workable split on this machine: keep the conda environment on the Linux
filesystem, where its hundreds of thousands of small files are fast, and keep
**read data on `/mnt/d`**. The 9p penalty hurts small-file access, which is why
the environment should not live there, but sequencing reads and `.pb.gz` trees
are large sequential files where it matters much less.

Move the distro to `D:` after the first launch (no Administrator needed):

```powershell
wsl --shutdown; wsl --export Ubuntu-24.04 D:\wsl\ubuntu-backup.tar
```

```powershell
wsl --unregister Ubuntu-24.04; wsl --import Ubuntu-24.04 D:\wsl\ubuntu D:\wsl\ubuntu-backup.tar
```

Then set the default user again, because `--import` resets it to root:

```powershell
ubuntu2404.exe config --default-user <your-unix-username>
```

Do **not** instead put the conda environment on `/mnt/d`. It works, but that
path is reached over the 9p protocol, where small-file I/O is roughly an order
of magnitude slower, and a conda environment is hundreds of thousands of small
files. Move the distro, not the environment.

---

## Step 2 — install the toolchain

Inside the WSL shell:

```bash
cd /mnt/d/College\ Stuff/freyja-abstain && bash scripts/setup_wsl.sh
```

The script is idempotent, so re-running it after a failure is safe. It:

1. checks the architecture, WSL version and free space, and refuses below ~15 GB
2. installs Miniforge (conda-forge by default, ships mamba, and avoids
   Anaconda's default channels whose terms of use should not be accepted by
   accident)
3. sets strict channel priority with `conda-forge` above `bioconda` — without
   strict priority the solver mixes channels and yields environments that
   install but misbehave
4. creates the environment from `environment.yml`
5. installs `wwabstain` editable
6. **invokes every tool** and prints its version

Step 6 is the one that matters. A conda package can resolve, install, and still
fail to run from a missing shared library or a glibc mismatch, so the script
treats "installed" and "works" as different claims.

Working directly off `/mnt/d` is fine for *source code* — it is a handful of
small files and you want the same checkout visible to both Windows and Linux.
Only the environment and the data need to live on the Linux filesystem.

---

## Step 3 — build a dated reference

```bash
bash scripts/fetch_usher_snapshot.sh 2022-06-01
```

```bash
bash scripts/build_barcode.sh 2022-06-01
```

### Why dated, and the mistake it prevents

Asking "could this method have flagged the lineage before it was designated?"
only means something against a reference that existed at the time. Analysing a
2022 sample against today's tree silently answers a much easier question,
because today's tree already contains the lineage being "discovered".

This is the most likely way to accidentally manufacture a good result here, and
**no downstream metric will reveal it**. The numbers would simply look good.

Two traps are handled in `build_barcode.sh`, both found by reading Freyja's
source, and neither of which produces an error when it bites:

1. **`lineagePaths.txt` is written to the process working directory, not
   `--outdir`.** Two dated builds in the same directory clobber each other's
   intermediate, and the loser silently inherits the winner's lineage paths.
   Each build therefore runs in its own `mktemp -d`.

2. **The non-classical lineage filter downloads `lineages.yml` at run time.**
   Building a 2022-dated barcode today applies present-day curation to a 2022
   reference — precisely the future knowledge the protocol exists to exclude.

Trap 2 is now closed, but the fix is the opposite of what the flag name
suggests, so it is worth stating exactly. In Freyja 2.0.8:

```python
@click.option('--noncl', is_flag=True, default=True, ...)
...
if noncl and pathogen == "SARS-CoV-2":
    # keep only lineages present in lineages.yml, downloaded THIS RUN
else:
    print("Including lineages not yet in cov-lineages.")
```

`--noncl` already defaults to `True` and has no `--no-noncl` counterpart, so
**passing it cannot disable the filter** — it only re-affirms it. An earlier
version of `build_barcode.sh` passed `--noncl` believing it opted out, and
would have produced precisely the leakage it existed to prevent while printing
a message claiming otherwise.

The only escape is `--pathogen`. With `manual`:

- `get_curated_lineage_data()` no-ops — it is SARS-CoV-2 only
- `get_cl_lineages()` takes its else branch, finds no config for `manual`,
  and downloads nothing
- the `lineages.yml` filter is skipped entirely

**Why the filter is leakage, in the direction that is easy to get backwards.**
`lineages.yml` fetched today reflects present-day curation. Applying it to a
2022 tree does not add future lineages — it *removes* lineages that existed in
2022 but were later withdrawn or renamed. The result is a 2022 reference
cleaner than the real one ever was, which flatters every detection and
lead-time number measured against it.

The cost of `--pathogen manual` is no cov-lineages filtering at all, so the
barcode retains tree-only lineages that cov-lineages never confirmed. That is
the right trade: an unfiltered contemporaneous reference is honest, a reference
filtered by the future is not.

Missing snapshot days are normal — `2021/05/13` genuinely 404s. The fetch
script walks back up to 7 days and records the date it **actually** got, never
the one requested. A run that silently used a tree three days off would make
every lead time wrong by three days.

---

## Step 4 — before fetching any reads: the primer scheme

This is the validity threat most likely to invalidate real-data results, and it
is not obvious.

`ivar trim` **excludes reads with no primers by default** (`-e` opts in). Supply
the wrong primer BED and one of two things happens silently:

- most reads are discarded, or
- primer bases are left in place, creating false alt alleles at
  primer-binding sites — positions no barcode can explain.

So **a wrong primer scheme looks exactly like a novel lineage**. It produces
unexplained signal at consistent genomic positions, which is the precise
signature this project treats as its detection target.

The metadata will not save you: `PRJNA1110039` has `DESIGN_DESCRIPTION` set to
the literal string `"NA"`, and its ARTIC V5.3.2 scheme is recoverable only from
the Heliyon paper. That same paper disagrees with the archive on the sequencing
instrument (NextSeq 550 vs MiSeq), so neither source is authoritative.

Infer the scheme from the reads instead. The tool is `ampseer`
(<https://github.com/nebiolabs/ampseer>), which is **Rust, not Python** — there
is no `pip install` for it:

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y
```

```bash
git clone https://github.com/nebiolabs/ampseer /opt/ampseer && cargo build --release --manifest-path /opt/ampseer/Cargo.toml
```

### What ampseer actually covers, and why that is a problem here

Verified from the repository: it differentiates **ARTIC v3, v4 and v4.1,
VarSkip 1a, VarSkip 2, VarSkip Long, and Midnight**, for Illumina and ONT.

`ARTIC V5.3.2` is **not in that list** — and that is precisely the scheme
`PRJNA1110039` uses, the largest well-characterised Indian project. So on the
main Indian dataset, ampseer cannot confirm the scheme; it can only fail to
recognise it. Last commit was 2024-02-27, which is consistent with V5 schemes
postdating active maintenance.

This weakens the mitigation rather than closing it. What survives:

- ampseer still **rules schemes out**. A V5.3.2 library that confidently
  matches ARTIC v4.1 is a red flag worth investigating.
- `unknown` remains actionable: **abstain on it** rather than guessing. A
  project whose whole claim is knowing when it cannot answer should not
  quietly guess its own primer scheme.
- For V5.3.2 specifically, fall back to checking observed coverage breakpoints
  against the published ARTIC V5.3.2 BED directly, and treat agreement as
  evidence rather than proof.

Record the scheme and how it was established — inferred, from a paper, or
assumed — as a per-sample field, and treat `assumed` as a reason to widen
abstention. An unexplained-signal result from a sample with an assumed primer
scheme is not evidence of a novel lineage.

**Licence note:** ampseer is AGPL-3.0 while this repository is MIT. Invoking it
as a separate executable keeps the two at arm's length; do not vendor its source
into this tree.


---

## Step 5 — the first real experiment

Fetch `PRJNA1031245` before anything else. It is 252 ONT amplicon runs of
**synthetic mixtures of known composition** spiked into real wastewater — real
reads with real ground truth.

Every number currently in this repository comes from the simulator in
`wwabstain/simulate.py`. `PRJNA1031245` is the one dataset that can *refute* it,
which makes it worth more than a larger set that can only agree. See
`manifests/global_wastewater.tsv`.

---

## Troubleshooting

| Symptom | Cause |
|---|---|
| `wsl --install` fails with a virtualisation error | Enable SVM/VT-x in UEFI. Reported as enabled on this machine. |
| `VERSION 1` in `wsl -l -v` | `wsl --set-version <distro> 2` |
| Solver runs for ages, then conflicts | `defaults` channel crept in. Check `conda config --show channels`: expect only `conda-forge` and `bioconda`, strict priority. |
| `matUtils: command not found` | Environment not activated: `conda activate wwabstain-bio` |
| `matUtils` installed but segfaults | Usually memory. The 2026 trees are ~178 MB compressed and expand to several GB; give WSL more RAM via `.wslconfig`. |
| Disk full mid-install | The distro is still on `C:`. See Step 1. |
| `sudo: a password is required`, and no password works | First-run password step failed; the account is locked. `wsl -d <distro> -u root passwd <user>` |
| `df` shows hundreds of GB free but installs fail | `df /` reports the vhdx maximum, not real space. Check `df /mnt/c`. |
| Barcode loads but `coherence()` is near 1.0 | Not a bug. Near-duplicate lineage columns mean individually unidentifiable abundances — use `abundance_identifiability()` before reporting per-lineage numbers. |
