# Freyja internals, UShER dated-snapshot barcode construction, and the wastewater read-to-frequency pipeline

**All claims dated 2026-12-24 / 2026-12-25 unless otherwise stated.** Verified against live pages and raw source files on those dates. Items I could not confirm are explicitly marked **UNVERIFIED**.

Freyja version observed: **2.0.8** (`--version` string in `freyja/_cli.py`; bioconda latest build `2.0.8-0`).

---

## 1. Freyja internals: the optimisation problem, subcommands, flags, outputs

### Takeaway
Freyja solves a **constrained least-absolute-deviations (L1) problem on the probability simplex**, in `cvxpy`, with the design matrix and observation vector both **scaled by `log2(depth+1)`**; the default solver is **CLARABEL**. The L1 residual at the optimum is already written out as the `resid` field of `demixing_result.tsv` — so an abstention layer has a native hook, though Freyja's own docs say `resid` "does not have an easy interpretation."

### Cited Findings — the optimisation problem (read from source)

Source file: `freyja/sample_deconv.py`, function `solve_demixing_problem` — [raw source](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py)

Verbatim fragments read from that file:

```python
dep = np.log2(depths+1)
A = np.array((df_barcodes*dep).T)
b = np.array(pd.to_numeric(mix)*dep)
x = cp.Variable(A.shape[1])
cost = cp.norm(A @ x - b, 1)
constraints = [cp.sum(x) == 1, x >= 0]
...
prob.solve(verbose=verbose, solver=solver_, **solver_kwargs)
rnorm0 = cp.norm(A @ x - b, 1).value
```

- **Objective:** minimise `||A x - b||_1` — an L1 (least-absolute-deviations) loss, *not* L2. — [sample_deconv.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py)
- **Constraints:** `sum(x) == 1` and `x >= 0` — i.e. `x` lives on the unit simplex (abundances sum to exactly 1). — [sample_deconv.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py)
- **Variable:** one abundance per candidate lineage, `x = cp.Variable(A.shape[1])`. — [same]
- **Depth weighting:** both the barcode matrix columns and the observed mixture are multiplied element-wise by `dep = log2(depths+1)`, so high-depth sites dominate the fit. `A = (df_barcodes*dep).T`, `b = mix*dep`. — [same]
- **Library:** `cvxpy` (`cp`). Confirmed as a bioconda dependency of the `freyja` package. — [bioconda freyja recipe](https://bioconda.github.io/recipes/freyja/README.html)
- **Solver:** selected by name; `ECOS` and `OSQP` are passed through directly, otherwise `CLARABEL` is used, with an optional thread limit. Default is `CLARABEL` (`--solver` default in `_cli.py`). — [sample_deconv.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py); [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)
- **Solver failure handling:** `cp.error.SolverError` is re-raised as a `ValueError` whose message suggests trying `--depthcutoff`. — [sample_deconv.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py)
- **Residual returned:** `rnorm = cp.norm(A @ x - b, 1).value` is returned as `rnorm` and nothing inside `sample_deconv.py` consumes it further. — [same]
- **Adaptive lasso (second stage, only when `adapt > 0`):** lineages with abundance above `a_eps` are retained, and the problem is re-solved with weights `1/sol[j]`; the added penalty term is `(rnorm0*adapt)*cp.norm(cp.multiply(solFlip, x), 1)` — so the penalty is scaled by the *first-stage residual*. — [same]
- **`--autoadapt`:** sets `adapt` to the median non-zero alternate frequency at non-lineage-defining sites, computed by `get_error_rate`. This is effectively an empirical per-sample error-rate estimate. — [same]
- **`--eps` enforcement:** post-hoc hard thresholding, `sol[sol < eps] = 0`, then survivors sorted descending. It is *not* a constraint inside the optimisation. — [same]

### Cited Findings — subcommand inventory (17 commands)

Read from `freyja/_cli.py`; Click derives the command name from the function name with underscores → hyphens. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py); cross-checked against the docs site TOC — [Freyja docs index](https://andersen-lab.github.io/Freyja/)

`demix`, `update`, `barcode-build`, `get-lineage-def`, `variants`, `boot`, `aggregate`, `plot`, `dash`, `relgrowthrate`, `extract`, `filter`, `covariants`, `plot-covariants`, `ampliconstat`, `cov-res`, `covariants-assign`.

Note: the subcommand is **`ampliconstat`** (singular, no trailing `s`) — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py); also used as `freyja ampliconstat --primer primer.bed --input_depth depth_files/test.depth` in the docs — [Command Line Workflow](https://andersen-lab.github.io/Freyja/src/wiki/command_line_workflow.html)

#### `freyja variants BAMFILE`
Options and defaults, verbatim from `_cli.py`: `--ref` (default `data/NC_045512_Hu-1.fasta`), `--variants` (no default / `Sentinel.UNSET`), `--depths` (no default), `--refname` (`''`), `--minq` (20), `--annot` (`''`), `--varthresh` (0.0). — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py); [variants docs](https://andersen-lab.github.io/Freyja/src/usage/variants.html)

- It is a thin wrapper that runs **samtools mpileup piped into iVar variants**. — [variants docs](https://andersen-lab.github.io/Freyja/src/usage/variants.html)
- Reference must be the same FASTA used for alignment; `--refname` is for multi-sequence BAMs. — [same]
- Alternative callers (e.g. LoFreq) can be used by passing a **VCF** to `--variants` plus a separate depth file; `--freqcol` (default `AF`) in `demix`/`boot` names the VCF frequency field. — [variants docs](https://andersen-lab.github.io/Freyja/src/usage/variants.html); [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)
- The documented standalone depth-file recipe: `samtools mpileup -aa -A -d 600000 -Q 20 -q 0 -B -f ref.fasta sample.bam | cut -f1-4 > sample.depth` — [variants docs](https://andersen-lab.github.io/Freyja/src/usage/variants.html)
  - So the **depths file is 4 columns, no header**: mpileup columns 1–4 = `chrom`, `pos`, `ref_base`, `depth`. Consistent with source, which reads depth from `df_depth.loc[:, 3]` (0-indexed column 3 = 4th column). — [sample_deconv.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py)
- **Variants TSV columns = iVar's columns**, in this order: `REGION, POS, REF, ALT, REF_DP, REF_RV, REF_QUAL, ALT_DP, ALT_RV, ALT_QUAL, ALT_FREQ, TOTAL_DP, PVAL, PASS, GFF_FEATURE, REF_CODON, REF_AA, ALT_CODON, ALT_AA` — [iVar manual](https://andersen-lab.github.io/ivar/html/manualpage.html)

#### `freyja demix VARIANTS DEPTHS`
Options and defaults, verbatim from `_cli.py` — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py), cross-checked on [demix docs](https://andersen-lab.github.io/Freyja/src/usage/demix.html):

| Flag | Default | Meaning |
|---|---|---|
| `--eps` | `1e-3` | minimum abundance reported per lineage (post-hoc threshold) |
| `--barcodes` | `''` | custom barcode file |
| `--meta` | `''` | custom lineage→variant metadata file |
| `--output` | `demixing_result.tsv` | output path |
| `--covcut` | `10` | depth threshold used **only** for the reported `coverage` percentage |
| `--confirmedonly` | flag, False | exclude unconfirmed lineages |
| `--depthcutoff` | `0` | exclude low-depth sites **and group identical barcodes** |
| `--lineageyml` | `''` | lineage hierarchy YAML |
| `--adapt` | `0.0` | adaptive-lasso penalty weight |
| `--a_eps` | `1e-8` | adaptive-lasso hard threshold |
| `--autoadapt` | flag, False | set `adapt` from the empirical error profile |
| `--region_of_interest` | `''` | JSON of regions for extra coverage estimates |
| `--relaxedmrca` | flag, False | assign a robust MRCA to collapsed clusters |
| `--relaxedthresh` | `0.9` | threshold for the robust-MRCA function |
| `--solver` | `CLARABEL` | cvxpy solver |
| `--max-solver-threads` | `1` | 0 = automatic |
| `--verbose-solver` | flag | solver verbosity |
| `--pathogen` | `SARS-CoV-2` | see pathogen list below |
| `--freqcol` | `AF` | frequency column name when input is a VCF |
| `--version` | eager flag | prints barcode version, `expose_value=False` |

Pathogen choices (from the docs pages for `demix`/`boot`/`barcode-build`): `SARS-CoV-2, MPX, H5Nx, H5Nx-cattle, H1N1, FLU-B-VIC, H3N2, MEASLESgenome, RSVa, RSVb, DENV1, DENV2, DENV3, DENV4, MTB` (+ `manual` for `barcode-build`). — [barcode-build docs](https://andersen-lab.github.io/Freyja/src/usage/barcode-build.html); [boot docs](https://andersen-lab.github.io/Freyja/src/usage/boot.html)

**`demix` output file format — this is the critical one for the project.**

`_cli.py` builds a single pandas Series and writes it with `sols_df.to_csv(output, sep='\t')`:

```
data=(localDict, sample_strains, abundances, error, cov)
index=['summarized', 'lineages', 'abundances', 'resid', 'coverage']
```
— [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

So **`demixing_result.tsv` is a tall 2-column TSV**: column 1 = field name, column 2 = the value, with the header cell for column 2 being the sample/filename. Documented example — [demix docs](https://andersen-lab.github.io/Freyja/src/usage/demix.html):

| (index) | filename |
|---|---|
| `summarized` | `[('Delta', 0.65), ('Other', 0.25), ('Alpha', 0.1)]` |
| `lineages` | `['B.1.617.2' 'B.1.2' 'AY.6' 'Q.3']` |
| `abundances` | `[0.5 0.25 0.15 0.1]` |
| `resid` | `3.14159` |
| `coverage` | `95.8` |

Plus, appended by `_cli.py` after the lineage/abundance strings are joined: **`pathogen`, `barcode_version`, `freyja_version`** rows. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

Field semantics per the docs — [demix docs](https://andersen-lab.github.io/Freyja/src/usage/demix.html):
- `summarized` — abundances summed by WHO designation, remainder grouped as `Other`
- `lineages` — identified lineages in **descending abundance order**
- `abundances` — estimated abundance per lineage (same order)
- `resid` — "residual of the weighted least absolute deviation problem"; **`-1` indicates a solver error**
- `coverage` — percent of sites with at least `--covcut` reads

Parsing caution: `lineages` and `abundances` are **space-separated strings** (numpy repr style), *not* comma-separated. `agg()` splits them on whitespace (`prepLineageDict`). — [freyja/utils.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/utils.py)

**`--depthcutoff` side effect:** lineages with identical barcodes after site exclusion are grouped and renamed `[lineage]-like(num)`, and a summary is written to **`[output-file]_collapsed_lineages.yml`**. — [demix docs](https://andersen-lab.github.io/Freyja/src/usage/demix.html)

**`--covcut` vs `--depthcutoff` — important distinction:** in `build_mix_and_depth_arrays`, `covcut` does *not* filter positions; it only computes `coverage = 100.*np.sum(df_depth.loc[:, 3] >= covcut)/df_depth.shape[0]`. — [sample_deconv.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py). Site exclusion is `--depthcutoff`'s job (per docs). The exact code path implementing `--depthcutoff` site dropping + barcode collapsing lives in `_cli.py`'s `demix` body; I confirmed the *behaviour* from the docs but did **not** read the exact lines — **UNVERIFIED at line level**.

**`--confirmedonly` implementation (read from `_cli.py`):** it filters on the **barcode index (lineage name) strings** — keeping only names that contain neither the substring `'proposed'` nor `'misc'`. It does *not* consult `curated_lineages.json`. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py). Corroborating: `updates.py`'s `get_curated_lineage_data` downloads `curated_lineages.json` but nothing reads or filters with it. — [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py)

**`--lineageyml`** supplies the lineage *hierarchy* (parent/child, aliases) used for summarisation and collapsing; the default source is outbreak.info's `lineages.yml`. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py); [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py)

#### `freyja boot VARIANTS DEPTHS` — bootstrap CIs
Options (from `_cli.py` and the docs): `--nb` 100, `--nt` 1, `--eps` 1e-3, `--barcodes` `''`, `--meta` `''`, `--output_base` `test`, `--boxplot` `''`, `--confirmedonly`, `--rawboots`, `--lineageyml`, `--depthcutoff` 0, `--relaxedmrca`, `--relaxedthresh` 0.9, `--bootseed` 0, `--solver` CLARABEL, `--pathogen`, `--autoadapt`, `--freqcol` AF, `--region_of_interest`. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py); [boot docs](https://andersen-lab.github.io/Freyja/src/usage/boot.html)

Doc/source discrepancy: the option is `--output_base`, but the docs example text uses `--output_basename`. **Use `--output_base`** (that is what `_cli.py` declares). — [boot docs](https://andersen-lab.github.io/Freyja/src/usage/boot.html); [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

**What the bootstrap resamples (from `bootstrap_parallel` / `perform_bootstrap` in `sample_deconv.py`):** — [sample_deconv.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py)
1. The total number of reads landing on lineage-defining positions is drawn first: `samplesDefining = rng.binomial(totalDepth, fracDefining, numBootstraps)`.
2. Per replicate, reads are **redistributed across lineage-defining positions by a multinomial draw weighted by depth**.
3. At each defining site, the alternate count is resampled with a **binomial** draw (**multinomial** where a site carries several alleles).
4. Each replicate is re-solved with `solve_demixing_problem` and mapped to constellations via `map_to_constellation`.
5. Replicates run in parallel via `joblib`; seed per replicate is `seed = bootseed + jj`, so runs are reproducible.

So: it is a **parametric read-count bootstrap over the lineage-defining sites**, *not* a resampling of reads from the BAM and *not* a bootstrap over barcodes/lineages. That is a meaningful limitation for an OOD layer — it cannot express uncertainty about the *reference set itself*.

**Outputs** — [boot docs](https://andersen-lab.github.io/Freyja/src/usage/boot.html):
- `<base>_lineages.csv` — percentiles per lineage
- `<base>_summarized.csv` — percentiles per WHO-designated VOI/VOC
- percentiles reported: **0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975**
- with `--rawboots`: `<base>_lineages_boot.csv` and `<base>_summarized_boot.csv` (raw replicate estimates)
- `--boxplot <fmt>` writes a boxplot (filename not documented — **UNVERIFIED**)

#### `freyja aggregate RESULTS`
Options: `--ext` (`''`), `--output` (`aggregated_result.tsv`). Positional `RESULTS` is a **directory** of demix outputs. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py); [aggregate docs](https://andersen-lab.github.io/Freyja/src/usage/aggregate.html)

Implementation, verbatim from `freyja/utils.py` — [utils.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/utils.py):
```python
def agg(results):
    allResults = [pd.read_csv(fn, skipinitialspace=True, sep='\t',
                              index_col=0) for fn in results]
    df_demix = pd.concat(allResults, axis=1).T
    df_demix.index = [x.split('/')[-1] for x in df_demix.index]
    return df_demix
```
→ **aggregated TSV = one row per demix file**, row label = the demix file's basename, columns = the demix field names (`summarized, lineages, abundances, resid, coverage, pathogen, barcode_version, freyja_version`). This confirms the tall/2-column layout of the per-sample demix file. The docs page does not state the columns; they are determined by the demix files. — [aggregate docs](https://andersen-lab.github.io/Freyja/src/usage/aggregate.html)

Docs inconsistency: the aggregate page's *examples* mention `--mincov` (default 60%), but `--mincov` is **not** an `aggregate` option — it belongs to `plot`/`dash`/`relgrowthrate`. — [aggregate docs](https://andersen-lab.github.io/Freyja/src/usage/aggregate.html); [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

#### `freyja plot AGG_RESULTS`
`--lineages` (flag), `--times` (`''`), `--interval` (`MS`; `D` daily or `M` monthly), `--output` (`mix_plot.pdf`), `--config` (None), `--mincov` (60.), `--windowsize` (14), `--lineageyml` (`''`), `--thresh` (0.01), `--writegrouped` (`''`), `--pathogen`. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

#### `freyja covariants INPUT_BAM`
`--reference` (`data/NC_045512_Hu-1.fasta`), `--annot` (`data/NC_045512_Hu-1.gff`), `--start_site` (0), `--end_site` (None), `--output` (`covariants.tsv`), `--min_quality` (20), `--min_depth` (10), `--threads` (1). — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

Related and **highly relevant to an OOD layer**: `freyja covariants-assign COVARIANTS`, which assigns observed co-occurring mutation sets (read-level haplotypes) to barcode lineages with explicit slack, and has an **`--unassigned` option with choices `other` | `drop`**, plus `--max_missing` (1) and `--max_extra` (0) and `--assign_by` (`majority` | `mrca`). It can also emit `--demix_output`. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

#### `freyja get-lineage-def LINEAGE`
`--barcodes` (default `data/usher_barcodes.feather`), `--annot` (None, GFF3, enables AA mutations), `--ref` (None, FASTA, required for AA), `--output` (None → stdout). Useful for sanity-checking a barcode row. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

#### `freyja ampliconstat`
`--primer` (primer BED, no default), `--input_depth` (no default), `--min_depth` (5), `--output_plot` (`amplicon_dropout_plot.png`), `--output_csv` (`amplicon_dropout.csv`). — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

### Inferences
- `resid` is the **only** native goodness-of-fit output. Because `A` and `b` are depth-weighted by `log2(depth+1)`, `resid` is **not normalised** — it scales with depth and with the number of covered sites, so it is *not* comparable across samples as-is. An abstention layer must normalise it (e.g. by `sum(dep)` or by the number of informative sites) before thresholding. This follows directly from the code but is not stated by any source.
- Because the simplex constraint is `sum(x) == 1` (equality, not `<= 1`), Freyja **cannot** represent "part of the sample is not explained by any reference lineage." All mass is forced onto known lineages. This is the structural reason an abstention/OOD layer is needed, and it is a direct reading of `constraints = [cp.sum(x) == 1, x >= 0]`. A natural project move is to add a slack column / relax to `sum(x) <= 1` and treat `1 - sum(x)` as unexplained fraction — but note this changes the problem and is not what Freyja does.
- `--autoadapt`'s `get_error_rate` (median non-zero ALT frequency at **non-defining** sites) is itself a usable OOD statistic: elevated signal at sites that no reference lineage defines is exactly the novel-lineage signature.
- `freyja boot` CIs reflect only **sampling noise in read counts at defining sites**; they will be narrow and over-confident when a genuinely novel lineage is present, because the model misspecification is not in the resampling scheme.

### Gaps
- Could not read the `demix` function body line-by-line for the exact `--depthcutoff` site-dropping and barcode-collapsing code (WebFetch would not reproduce long function bodies). Behaviour is documented; line-level mechanics **UNVERIFIED**.
- `--boxplot` output filename for `freyja boot` is not documented. **UNVERIFIED**.
- The Freyja paper's Methods (Karthikeyan et al., *Nature* 2022, PMC9433318) could not be fetched — PMC served a reCAPTCHA browser-check page on both `ncbi.nlm.nih.gov/pmc/...` and `pmc.ncbi.nlm.nih.gov/...`. All optimisation details above therefore come from the *current source code* (v2.0.8), which is more authoritative for implementation anyway, but note the paper may describe the 2022 formulation, which could differ.
- A real bug observed in `_cli.py`: the `dash` subcommand declares `--headerColor` / `--bodyColor` while the function parameters are `headercolor` / `bodycolor`; Click's name mapping may not match, which would raise a `TypeError`. Reported as an observation from reading the file — **not independently confirmed by running it**. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)

---

## 2. Barcode construction from an UShER mutation-annotated tree

### Takeaway
The entire barcode build is: **`matUtils extract -i <tree.pb[.gz]> -C lineagePaths.txt`**, then a pure-pandas transform of the `from_tree_root` mutation paths into a **strictly binary** lineages × nucleotide-substitution matrix, with reversion cancellation and mutation-chain collapsing, then an optional filter to cov-lineages-confirmed names, then write to `usher_barcodes.csv` or `usher_barcodes.feather`. This is only ~4 lines of real logic and is fully reproducible for any dated tree.

### Cited Findings — the exact matUtils invocation

Verbatim from `freyja/updates.py` (functions `convert_tree` and `convert_tree_custom`) — [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py):

```python
var_cmd = f"matUtils extract -i {tree_path} -C lineagePaths.txt"
subprocess.run(var_cmd, shell=True, executable="/bin/bash",
               stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
```

- `convert_tree(loc_dir)` builds `tree_path` as `loc_dir` + the filename **`public-latest.all.masked.pb.gz`**; `convert_tree_custom(tree_path)` takes the path directly. `freyja barcode-build --pb <path>` calls `convert_tree_custom(pb)`; `freyja update --buildlocal` calls `convert_tree(locDir)`. — [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py); [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)
- **No gunzip step anywhere in Python** — the `.pb.gz` is handed to `matUtils` compressed. — [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py)
- `subprocess.run(..., executable="/bin/bash")` — hard dependency on bash. Native Windows Python will fail; WSL2 is fine.
- `-C` / `--clade-paths` is documented as: writes **the mutation path defining each clade in the subtree** to a file. — [matUtils docs](https://usher-wiki.readthedocs.io/en/latest/matUtils.html)
- Freyja uses `-C`, **not** `-A`/`--all-paths`. `--all-paths (-A)` writes mutations assigned to *each node* in depth-first order — a different, much larger output. — [matUtils docs](https://usher-wiki.readthedocs.io/en/latest/matUtils.html)
- `lineagePaths.txt` is passed as a **bare relative path** and is resolved against the process CWD, not `--outdir`. — [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py). (`_cli.py`'s `barcode_build` does delete `lineagePaths.txt` afterwards — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py).) **Implementation note: run the build from a dedicated empty working directory.**

Other matUtils flags confirmed on the docs page (useful for the project): `--input-mat (-i)`, `--write-mat (-o)`, `--samples (-s)`, `--clade (-c)`, `--write-vcf (-v)`, `--collapse-tree (-O)` (only with `--write-mat`), `--mutation (-m)`, `--nearest-k (-k)`, `--write-tree (-t)`, `--write-json (-j)`, `--metadata (-M)`, `--get-representative (-r)`, `--reroot (-y)`. — [matUtils docs](https://usher-wiki.readthedocs.io/en/latest/matUtils.html)

`matUtils summary` flags (for QC / counting lineages on a dated tree): `-i` (required), `-g` input GTF, `-f` input FASTA, `-d` output directory, `-s` samples+parsimony TSV, `-c` clades + sample counts TSV, `-m` mutations + occurrence counts TSV, `-t` translate, `-a` aberrant nodes, `-H` haplotypes, `-C` samples↔clades, `-R` RoHo, `-E` expanded RoHo, `-A` get-all. — [matUtils docs](https://usher-wiki.readthedocs.io/en/latest/matUtils.html)
**→ `matUtils summary -i <dated.pb.gz> -c clades.tsv` is the cheap way to get "how many lineages existed as of date D".**

### Cited Findings — `lineagePaths.txt` format and the paths→barcodes transform

Source file: `freyja/convert_paths2barcodes.py` — [raw source](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/convert_paths2barcodes.py)

Verbatim:
```python
def parse_tree_paths(df):
    df = df.set_index('clade')
    # Make sure to check with new tree versions, lineages could get trimmed.
    df = df.drop_duplicates(keep='last')
    df['from_tree_root'] = df['from_tree_root'].fillna('')
    df['from_tree_root'] = df['from_tree_root']\
        .apply(lambda x: x.replace(' ', '').strip('>').split('>'))
    return df
```
```python
if __name__ == '__main__':
    fn = sys.argv[1]
    df = pd.read_csv(fn, sep='\t')
    df = parse_tree_paths(df)
    df_barcodes = convert_to_barcodes(df)
    df_barcodes = reversion_checking(df_barcodes)
    df_barcodes2 = check_mutation_chain(df_barcodes)
    # df_barcodes.to_csv('data/usher_barcodes.csv')
```

- **Input format:** tab-delimited (`sep='\t'`), with at least the columns **`clade`** and **`from_tree_root`**. `from_tree_root` is a root-to-clade mutation path with steps separated by **`>`**; multiple mutations at one node are **comma-joined**; spaces are stripped. — [convert_paths2barcodes.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/convert_paths2barcodes.py)
- **Mutation notation: `<REF><1-based position><ALT>`, e.g. `C241T`, `C14408T`.** The position parser is `return int(x[1:(len(x)-1)])` in `sortFun`. So single-character ref and alt only — **nucleotide substitutions only; indels are not representable in this notation.** — [same]
- **Pipeline order:** `parse_tree_paths` → `convert_to_barcodes` (per-clade `value_counts` of mutations; comma-joined columns split out and added into single-mutation columns; `groupby(level=0).sum()` on the transpose merges duplicate columns) → `reversion_checking` → `check_mutation_chain` (loops until no chains remain, re-running `reversion_checking` each round). — [same]
- **Reversion cancellation**, verbatim:
  ```python
  flipPairs = [(d, d[-1] + d[1:len(d)-1]+d[0]) for d in df_barcodes.columns
               if (d[-1] + d[1:len(d)-1]+d[0]) in df_barcodes.columns]
  ```
  For each `C241T` / `T241C` pair, the **minimum of the two counts per clade is subtracted from both**, leaving only the net lineage-defining mutation; all-zero columns are dropped. — [same]
- **Mutation chains:** `identify_chains` finds two mutations at the same site where the first's ALT equals the second's REF (e.g. `C241T` then `T241G`), keeping only pairs co-observed in ≥1 clade and one chain per site; `check_mutation_chain` replaces the pair with a **combined mutation** built from the first's REF and the second's ALT (`C241G`), setting 1 for clades carrying both and decrementing the constituents. — [same]
- **Values are binary.** Enforced by an assertion, verbatim:
  ```python
  assert df_barcodes.isin([0, 1]).all(
      axis=None
  ), "Barcode matrix should be binary"
  ```
  Note the *intermediate* matrix out of `convert_to_barcodes` is integer **counts**, not binary; only the post-reversion/post-chain matrix is asserted binary. — [same]
- **Row index = clade/lineage names; column names = mutation strings.** — [same]
- The standalone script's `to_csv` line is **commented out** — running `python convert_paths2barcodes.py lineagePaths.txt` writes nothing. The real write happens in `_cli.py`. — [same]

### Cited Findings — filtering and file writing (`freyja barcode-build`)

From `_cli.py`'s `barcode_build` — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py):
- `--noncl` (default **True**) applies only when `pathogen == "SARS-CoV-2"`: it reads **`lineages.yml`** from `locDir`, collects each entry's `name`, and keeps only barcode rows whose index is in that list. For other pathogens it prints "Including lineages not yet in cov-lineages."
- Write: `--format csv` → `df_barcodes.to_csv(os.path.join(locDir, 'usher_barcodes.csv'))`; otherwise → `df_barcodes.reset_index().to_feather(os.path.join(locDir, 'usher_barcodes.feather'))`.
  **→ The feather file has the lineage names in a reset-index column, not as the DataFrame index.** When loading a feather barcode file you must re-set the index; when loading the CSV you use `index_col=0`.
- It also writes **`lineage_mutations.json`** and deletes `lineagePaths.txt`.
- CLI: `freyja barcode-build --pb <tree.pb> --outdir <dir> [--redo] [--noncl] [--pathogen SARS-CoV-2|...|manual] [--format feather|csv]`; `--pb` default `Sentinel.UNSET`, `--outdir` default `Sentinel.UNSET`, `--redo` default False. — [barcode-build docs](https://andersen-lab.github.io/Freyja/src/usage/barcode-build.html)
- The docs page for `barcode-build` **does not mention matUtils at all** — that dependency is only visible in the source. — [barcode-build docs](https://andersen-lab.github.io/Freyja/src/usage/barcode-build.html)

### Cited Findings — where prebuilt barcodes are hosted

From `updates.py` (`freyja update`) — all via `urllib.request.urlretrieve` / `requests.get`, **not** curl/wget, and **not** S3 — [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py):
- Barcodes + metadata from `https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/data`: **`usher_barcodes.feather`**, **`last_barcode_update.txt`**, **`lineage_mutations.json`**
- Pathogen config: `https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/data/pathogen_config.yml`
- Tree: `https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/public-latest.all.masked.pb.gz`
- Curated lineages: `https://raw.githubusercontent.com/outbreak-info/outbreak.info/master/web/src/assets/genomics/curated_lineages.json`
- Lineage hierarchy: `https://raw.githubusercontent.com/outbreak-info/outbreak.info/master/curated_reports_prep/lineages.yml` (saved as `lineages.yml`)
- Other pathogens: barcode URL taken from `pathogen_config.yml`; writes `last_barcode_update_other.txt` with `Pathogen:YYYY-MM-DD` lines.

**Historical/timestamped barcodes:** the repo [andersen-lab/Freyja-data](https://github.com/andersen-lab/Freyja-data) holds "Previous versions of Freyja barcodes and metadata files," with directories `history_barcode_diffs/`, `history_barcodes/`, `history_lineage_hierarchy/`, `history_metadata/`, plus current-state files `barcoded_lineages.txt`, `usher_barcodes.csv.gz`, `usher_barcodes.feather`, `curated_lineages.json`, `lineage_mutations.json`, `lineages.yml`, `all_diffs.txt`, and scripts `agg_diffs.sh`, `clean_diff.py`, `update_csv.py`. — [Freyja-data](https://github.com/andersen-lab/Freyja-data)

Observed naming in `history_barcodes/`: a pattern of the form `usher_barcodes<NN>_<NN>_<YYYY>-<MM>-<DD>` with extension `.csv.gz` (2024 files) or `.feather` (2025–2026 files); e.g. `usher_barcodes02_08_2026-01-06.feather`. The GitHub tree view paginates at 100 entries, so the directory is larger than the 100 files visible. The meaning of the two numeric prefix fields is **not documented — UNVERIFIED**. — [history_barcodes listing](https://github.com/andersen-lab/Freyja-data/tree/main/history_barcodes)

### Cited Findings — barcode matrix size
- `barcoded_lineages.txt` (current barcoded lineage list) contains **one Pango lineage name per line, several thousand lines**, starting `B, B.15, B.20, B.27, B.55` and ending `XDD.1.1, XDD.1.1.1, XDJ, XDV, XDV.1` as of 2026-12-24. An exact line count could not be obtained through the fetch tool. — [barcoded_lineages.txt](https://raw.githubusercontent.com/andersen-lab/Freyja-data/main/barcoded_lineages.txt)
- **I could not verify the number of mutation columns.** The docs' "Lineage Barcode Extract" tutorial reads `usher_barcodes.csv` with the first column as index and lineage names as the index, then drops all-zero mutation columns for a chosen subset — but shows no example matrix. — [Lineage Barcode Extract](https://andersen-lab.github.io/Freyja/src/wiki/lineage_barcode_extract.html)

### Inferences
- Reproducing a **time-truncated barcode** for date D is exactly: download `public-D.all.masked.pb.gz`, run `freyja barcode-build --pb public-D.all.masked.pb.gz --outdir barcodes_D --format csv` from a clean CWD. That gives you a leakage-free reference as of D, provided you also truncate the `--noncl` filter list (see below).
- **Leakage trap the student must handle:** `--noncl` filters against `lineages.yml` *downloaded today*. If you build a 2022 barcode but filter against a 2026 `lineages.yml`, you leak future lineage names into the *filter* (it can only remove rows, so it cannot add future lineages — but it can retroactively *keep* a lineage that was only confirmed later, and it can *drop* a lineage name that was later renamed). To be strictly leakage-free, either pass `--pathogen manual` / disable the cov-lineages filter, or supply a `lineages.yml` snapshot from `Freyja-data/history_lineage_hierarchy/` dated ≤ D. This is my inference from the `--noncl` code path plus the `updates.py` download URLs, not a documented procedure.
- The binary-assertion means any dated tree whose paths produce a non-cancellable double mutation will **hard-crash** the build with `AssertionError: Barcode matrix should be binary`. Expect to hit this on some older/odd snapshots; budget for it.
- Because barcodes are nucleotide-substitution-only, any OOD signal carried by indels (e.g. ORF1a deletions typical of Omicron sublineages) is invisible to the deconvolution and is a free source of novel-lineage evidence for the abstention layer.

### Gaps
- Exact barcode matrix dimensions (lineages × mutation columns) for the current or any dated build — not stated anywhere I could read. Must be measured by running the build.
- Whether `matUtils extract -i` transparently accepts a **gzipped** `.pb.gz` is not stated in the matUtils docs. Freyja hands it a `.pb.gz` with no decompression, which strongly implies it does, but this is **UNVERIFIED by documentation** — test it first with `matUtils summary -i public-latest.all.masked.pb.gz`.
- Whether the small `lineageTree.<date>.pb` (4.8 MB) in each dated directory can substitute for the 178 MB full tree in a barcode build — **UNVERIFIED**. It is much cheaper and worth testing, but no source confirms its contents include the full per-clade mutation paths Freyja needs.

---

## 3. Dated UShER snapshots on UCSC hgdownload

### Takeaway
`https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/` carries a **`YYYY/MM/DD/`** hierarchy going back to **2021-05-25**, and the tree is **still being built daily in December 2026** (latest snapshot 2026-12-23). File naming and the file *set* changed substantially between 2021 and 2026, and the full masked tree grew from **13 MB to 178 MB**.

### Cited Findings — structure and currency
Top level, as listed on 2026-12-24 — [UShER_SARS-CoV-2 index](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/):

| File | Modified | Size |
|---|---|---|
| `public-latest.all.masked.ShUShER.pb.gz` | 2026-12-23 11:55 | 118M |
| `public-latest.all.masked.pb.gz` | 2026-12-23 11:15 | **178M** |
| `public-latest.all.masked.taxonium.jsonl.gz` | 2026-12-23 11:52 | 331M |
| `public-latest.all.masked.vcf.gz` | 2026-12-23 11:31 | 680M |
| `public-latest.all.nwk.gz` | 2026-12-23 11:31 | 124M |
| `public-latest.metadata.tsv.gz` | 2026-12-23 11:38 | 133M |
| `public-latest.version.txt` | 2026-12-23 11:40 | 126 B |

Year directories present: `2021/ 2022/ 2023/ 2024/ 2025/ 2026/`. — [same]

**`public-latest.version.txt` contents, verbatim** (fetched 2026-12-24) — [version.txt](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/public-latest.version.txt):
> 8,473,440 genomes from GenBank, COG-UK and CNCB (2026-12-23); sarscov2phylo 13-11-20 tree with newer sequences added by UShER

**→ The tree is actively maintained as of 2026-12-23, with 8,473,440 genomes.**

`2026/12/` contains day directories `01/` through `23/` — i.e. **one per calendar day, no gaps in that month**, latest `23/` modified 2026-12-23 12:07. — [2026/12/ index](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2026/12/)

### Cited Findings — a modern dated directory (2026-12-23)
— [2026/12/23/ index](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2026/12/23/)

| File | Size |
|---|---|
| `cladeToPublicName.tsv.gz` | 78M |
| `lineageToPublicName.tsv.gz` | 87M |
| `lineageTree.2026-12-23.pb` | **4.8M** |
| `public-2026-12-23.all.masked.ShUShER.pb.gz` | 118M |
| `public-2026-12-23.all.masked.pb.gz` | **178M** |
| `public-2026-12-23.all.masked.taxonium.jsonl.gz` | 331M |
| `public-2026-12-23.all.masked.vcf.gz` | 680M |
| `public-2026-12-23.all.nwk.gz` | 124M |
| `public-2026-12-23.metadata.tsv.gz` | 133M |
| `public-2026-12-23.version.txt` | 126 B |

So **yes** — `public-YYYY-MM-DD.all.masked.pb.gz` is the exact per-date analogue of `public-latest.all.masked.pb.gz`, which is the file `freyja update` downloads and feeds to `matUtils extract -C`. Feeding a dated file to `freyja barcode-build --pb` is the intended, supported path (`--pb` is documented as "protobuf tree"). — [barcode-build docs](https://andersen-lab.github.io/Freyja/src/usage/barcode-build.html); [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py)

### Cited Findings — gotchas, verified
1. **Snapshots start 2021-05-25, not earlier.** `2021/` contains month dirs `05/ 06/ 07/ 08/ 09/ 10/ 11/ 12/`, and `2021/05/` contains only days `25/ 26/ 27/ 28/ 29/ 30/ 31/`. — [2021/ index](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2021/); [2021/05/ index](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2021/05/)
2. **Missing days do occur** — `2021/05/13/` returns **HTTP 404**, confirming that not every calendar date resolves; your downloader must handle 404 and fall back to the nearest available date. — fetch of `https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2021/05/13/` returned 404 on 2026-12-24.
3. **File naming changed over time.** The 2021-05-25 directory contains — [2021/05/25/ index](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2021/05/25/):

   | File | Size |
   |---|---|
   | `cladeToPublicName.gz` | 4.7M  *(no `.tsv` in the name)* |
   | `lineageToPublicName.gz` | 1.6M  *(no `.tsv`)* |
   | `public-2021-05-25.all.masked.nextclade.pangolin.pb.gz` | 13M  *(this variant no longer exists)* |
   | `public-2021-05-25.all.masked.pb` | 60M  *(uncompressed `.pb`, no longer published)* |
   | `public-2021-05-25.all.masked.pb.gz` | 13M |
   | `public-2021-05-25.all.masked.vcf.gz` | 52M |
   | `public-2021-05-25.all.nwk.gz` | 8.3M |
   | `public-2021-05-25.metadata.tsv.gz` | 7.5M |
   | `public-2021-05-25.version.txt` | 124 B |

   Differences from 2026: no `ShUShER.pb.gz`, no `taxonium.jsonl.gz`, no `lineageTree.<date>.pb`; extra `nextclade.pangolin.pb.gz` and uncompressed `.pb`; `cladeToPublicName`/`lineageToPublicName` lacked `.tsv`.
   **The one file name that is stable across the whole 2021-05-25 → 2026-12-23 range is `public-YYYY-MM-DD.all.masked.pb.gz`.** Build your downloader around that and nothing else.
4. **Tree size growth is ~14×**: `public-*.all.masked.pb.gz` went from **13 MB (2021-05-25)** to **178 MB (2026-12-23)**. — [2021/05/25/](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2021/05/25/); [2026/12/23/](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2026/12/23/)
5. **"masked" is in the filename** — these are the problematic-site-masked trees. UCSC publishes only the masked variant of `all.*` in these directories; there is no unmasked `public-*.all.pb.gz` in either the 2021 or 2026 listings. — [both indices above]

### Inferences
- A sensible dated-snapshot experiment design: pick quarterly anchor dates (e.g. first Monday of each quarter from 2021-07 to 2026-10), probe `/{YYYY}/{MM}/{DD}/public-{date}.all.masked.pb.gz` with HEAD, walk forward one day on 404, and cache the resolved date in a manifest so the whole thing is reproducible.
- Disk: ~20 dated trees across 2021–2026 averaging maybe 80–120 MB each ⇒ ~2 GB of `.pb.gz`, trivial against a 200–400 GB budget. The *expensive* artefacts are the VCFs (680 MB each) and metadata (133 MB each) — **do not download those**; the barcode build needs only the `.pb.gz`.
- Masking is a *confound for the OOD layer*: masked sites are excluded from the tree's mutation paths, so they never appear as barcode columns, so alternate signal observed at those positions in the reads will always look "unexplained." The abstention layer should intersect against the UShER problematic-sites mask, or it will systematically fire on masked positions. This is my inference from the file naming; I did not locate the specific mask VCF used for these builds.

### Gaps
- The exact list of masked positions / which problematic-sites VCF version UCSC applies on each date is not stated in these directory listings. **UNVERIFIED** — would need the UShER/UCSC build scripts.
- Whether every day from 2021-05-25 to 2026-12-23 exists was not exhaustively enumerated; I confirmed the full month of 2026-12 (01–23 present), 2021-05 (25–31 only), and one 404 (2021-05-13).
- No published statement found on how long UCSC retains dated directories (i.e. whether 2021 directories are guaranteed to persist).

---

## 4. The read-to-frequency pipeline

### Takeaway
The canonical, Freyja-compatible route is: **SRA Toolkit `fasterq-dump` → `fastp` → `minimap2`/`bwa mem` → `samtools sort` → `ivar trim -b <primer.bed>` → `samtools sort` → `freyja variants` (which internally runs `samtools mpileup | ivar variants`) → `freyja demix`.** Freyja's own docs start at the BAM and explicitly defer alignment/trimming to the iVar manual. Unknown primer schemes break primer trimming, and the only tool I found that *identifies* the scheme from reads is NEB's **ampseer**.

### Cited Findings — the pipeline, verified step by step
- Freyja's own documented workflow starts from a BAM and contains **no** FASTQ→BAM commands; it points to the iVar manual for alignment and trimming. Its commands, verbatim — [Command Line Workflow](https://andersen-lab.github.io/Freyja/src/wiki/command_line_workflow.html):
  ```bash
  mkdir variants_files depth_files demix_files
  freyja variants test.bam --variants variants_files/test.variants.tsv --depths depth_files/test.depth --ref NC_045512_Hu-1.fasta
  freyja update
  freyja ampliconstat --primer primer.bed --input_depth depth_files/test.depth
  freyja demix variants_files/test.variants.tsv depth_files/test.depth --output demix_files/test.output --confirmedonly
  freyja aggregate demix_files/ --output bunch_of_files.tsv
  ```
  (`freyja ampliconstat` default min depth for "amplified" status is 5 reads.)
- **`freyja variants` = samtools mpileup + iVar variants**, run after iVar primer trimming. — [variants docs](https://andersen-lab.github.io/Freyja/src/usage/variants.html)
- **iVar's recommended mpileup settings**, verbatim from the iVar manual — [iVar manual](https://andersen-lab.github.io/ivar/html/manualpage.html):
  ```
  samtools mpileup -aa -A -d 0 -B -Q 0 --reference [<reference-fasta>] <input.bam> | ivar variants -p <prefix> [-q <min-quality>] [-t <min-frequency-threshold>] [-m <minimum depth>] [-r <reference-fasta>] [-g GFF file]
  ```
  Example: `samtools mpileup -aa -A -d 600000 -B -Q 0 test.trimmed.bam | ivar variants -p test -q 20 -t 0.03 -r test_reference.fa -g test.gff`
  The manual explicitly says **`-B` (disable BAQ) must be used**, because supplying a reference otherwise drops the reference base quality to 0 in mpileup output. — [same]
- **`ivar trim` usage and flags**, verbatim — [iVar manual](https://andersen-lab.github.io/ivar/html/manualpage.html):
  ```
  ivar trim -i [<input.bam>] -b <primers.bed> [-p <prefix>] [-m <min-length>] [-q <min-quality>] [-s <sliding-window-width>]
  ```
  | Flag | Meaning |
  |---|---|
  | `-i` | sorted BAM with aligned reads (stdin if omitted) |
  | `-b` | **(Required)** BED file with primer sequences and positions |
  | `-f` | primer-pair TSV (left/right primer names per amplicon, tab-separated); if provided, reads are filtered by amplicon overlap before trimming |
  | `-m` | min read length to retain after trimming (default: 50% of the mean length of the first 1000 reads) |
  | `-q` | min quality threshold for the sliding window (default 20) |
  | `-s` | sliding-window width (default 4) |
  | `-e` | include reads with no primers (by default they are **excluded**) |
  | `-k` | keep reads that would be dropped, marked QCFAIL, for reanalysis |
  | `-p` | output BAM prefix (stdout if omitted) |
- **iVar variants output columns** (= the `freyja variants` TSV columns), in order: `REGION, POS, REF, ALT, REF_DP, REF_RV, REF_QUAL, ALT_DP, ALT_RV, ALT_QUAL, ALT_FREQ, TOTAL_DP, PVAL, PASS, GFF_FEATURE, REF_CODON, REF_AA, ALT_CODON, ALT_AA`, with `PASS` = "Result of p-value <= 0.05" and `PVAL` = "p-value of fisher's exact test". — [iVar manual](https://andersen-lab.github.io/ivar/html/manualpage.html)

### Cited Findings — established pipelines
- **nf-core/viralrecon**: `--genome 'MN908947.3'` is "supported out-of-the-box" for the most commonly used ARTIC primer sets; schemes are selected with `--primer_set artic` + `--primer_set_version 3` (example shown); `--protocol amplicon` for Illumina; custom BED via `--primer_bed` with `--primer_left_suffix` / `--primer_right_suffix` (example `'_F'` / `'_R'`) and an optional `--ivar_trim_offset 5` (SWIFT example). It calls **Freyja** and exposes `--freyja_barcodes`, `--freyja_lineages`, `--skip_freyja_boot`. Named tools on the usage page: Cutadapt, iVar (implied via `--ivar_trim_offset`), Freyja, MultiQC; ARTIC `minion` is Nanopore-only. — [viralrecon usage docs](https://nf-co.re/viralrecon/latest/docs/usage)
  - **This is the single most useful finding for the student: viralrecon already runs Freyja with user-supplied barcodes (`--freyja_barcodes`), which is exactly the hook needed for a time-truncated reference.**
  - The usage page only *exemplifies* ARTIC v3; it does not enumerate supported versions. Which `--primer_set_version` values are valid is **UNVERIFIED** — check `nf-core/configs` genomes config.
- **CDC `CDCgov/aquascope`**: successor to C-WAP, a Nextflow DSL2 (≥21.04.0) "best-practice pipeline for early detection of SARS-CoV variants of concern in shotgun metagenomic sequencing data from wastewater," runnable with Docker, Singularity or conda; docs at cdcgov.github.io/aquascope. Results are explicitly **not CLIA certified, research use only**. The README excerpt does not list per-step tools, versions, the Freyja version, primer-scheme handling, or I/O — **UNVERIFIED**; see `CITATIONS.md`, `nextflow.config`, `nextflow_schema.json`, `VERSION` in the repo. — [aquascope](https://github.com/CDCgov/aquascope)
- **CDC/FDA `CFSAN-Biostatistics/C-WAP`**: **no longer actively maintained as of 2023-06-30**, README points to Aquascope as successor. Steps: reference + FASTQ → **Bowtie2** align → **Kraken2** taxonomy screen → **samtools** → **iVar** variant calling → composition via **Kallisto**, linear regression, **Kraken2/Bracken**, and **Freyja** → HTML/PDF report. Primers supplied as a BED via `--primers`; **no automatic scheme detection documented**. Example: `startWorkflow.nf --platform i --primers path/to/bed --in path/to/fastq/ --out path/to/outputDir`. Inputs must be `fastq.gz` (`.sam`/`.bam`/uncompressed `.fastq` are a fatal error). Outputs include `freyja.demix`, `freyja_boot_lineages.csv`, `kallisto_abundance.tsv`, `linearDeconvolution_abundance.csv`, `lineage_report.csv` (Pangolin), `consensus.fa`, `breadthVcov.csv`, `pos-coverage-quality.tsv`, `mutationTable.csv`, `primer_hit_counts.tsv`, `qc-flags`. Install needs Nextflow v21.12.1, Conda, Micromamba v1.0.0, Ghostscript, and a **~50 GB Kraken2 standard DB** (`K2_STD_DB_PATH`); `prepare_envs.sh` can take hours on first run. — [C-WAP](https://github.com/CFSAN-Biostatistics/C-WAP)
  - **Directly relevant:** C-WAP already runs *four* deconvolution methods side by side, so it is a ready-made multi-method comparison baseline — and its `qc-flags` output is prior art for sample-level quality gating.
- **V-pipe / LolliPop** (the European alternative to Freyja): **LolliPop** does kernel-based deconvolution that "leverages the time series nature of the samples," works alongside **COJAC** for variant identification, and underpins Swiss federal wastewater surveillance across ten treatment plants. CLI: `lollipop generate-mutlist`, `lollipop getmutations from-basecount`, `lollipop deconvolute` (README usage text spells it `deconvolution`; help text uses `deconvolute` — discrepancy noted). Inputs: COJAC-format variant-definition YAMLs, per-sample basecount TSVs (from V-pipe's `aln2basecnt`), a combined mutation table with location+date, and config files for variants / kernel / deconvolution params (kernel: box or Gaussian with bandwidth; regressor e.g. `robust`; bootstrapping, Wald CIs, logit-scale estimation, minimum tolerance). Outputs: a table of location/date/variant/proportion and an optional dashboard JSON. Installed via Bioconda (recommended), pip, or Poetry. — [LolliPop](https://github.com/cbg-ethz/LolliPop)
  - **Note for the project:** LolliPop already does *robust* regression and bootstrapped CIs across a time series — a strong comparator for an abstention layer, and the "robust regressor" idea is the closest existing analogue to outlier/OOD handling in this space.

### Cited Findings — primer schemes and BED files
- **ARTIC legacy repo** [artic-network/primer-schemes](https://github.com/artic-network/primer-schemes): the SARS-CoV-2 directory is **`nCoV-2019`**, with a `SARS-CoV-2` alias kept for backwards compatibility; versioned subdirectories exist but are not listed on the landing page. Per-version file extensions: **`.primer.bed`, `.insert.bed`, `.reference.fasta`, `.tsv`**; the old `scheme.bed` files are **deprecated**, kept only for backward compatibility, superseded by `*.primer.bed` in the 2020 update.
- **Current ARTIC scheme home** [quick-lab/primerschemes](https://github.com/quick-lab/primerschemes): schemes are addressed as **`{schemename}/{ampliconsize}/{version}`** under `primerschemes/`, with required files **`primer.bed`**, **`reference.fasta`**, **`info.json`** per version. `schemename` is `{group}-{target}`, e.g. **`artic-sars-cov2`**; `ampliconsize` is the amplicon length in nt; `version` is `vz.y.x[-abc]` where `z` = full redesign, `y` = primer changes, `x` = concentration changes, and `-abc` marks a remap to a new reference. Top level also has `aliases.json` and `index.json`, and `primal-page create` generates `info.json` and normalises a BED+FASTA into `primer.bed`/`reference.fasta`.
  - **→ `index.json` and `aliases.json` at the repo root are the machine-readable catalogue to resolve a scheme name/version to a BED URL.**
  - The landing page did **not** confirm the presence of specific versions (v4.1, v5.3.2, midnight, varskip) — those names did not appear. **UNVERIFIED**; resolve via `index.json`.
- **What breaks with an unknown scheme / is there an inference tool?** A targeted search found **no tool that reconstructs a primer scheme from a BAM**. Existing tools go the other direction (BED in): `samtools ampliconstats [options] primers.bed in.bam`, iVar (deduces amplicon extents from primer names in the BED), fgbio `AssignPrimers`, `align_trim`, and ACI (per-amplicon depth from BAM+BED). — [samtools ampliconstats](https://www.htslib.org/doc/samtools-ampliconstats.html); [ACI](https://github.com/erinyoung/ACI); [fgbio AssignPrimers](https://fulcrumgenomics.github.io/fgbio/tools/latest/AssignPrimers.html); [align_trim](https://pypi.org/p/align_trim)
- **The one scheme-identification tool: NEB `ampseer`** — [nebiolabs/ampseer](https://github.com/nebiolabs/ampseer). It reads FASTQ and identifies **which multiplex PCR primer set was used**, distinguishing **ARTIC v3, ARTIC v4, ARTIC v4.1, VarSkip 1a, VarSkip 2(a), Midnight, and VarSkip Long**, on Illumina or ONT. Method: check read ends in **16 bp chunks** against expected primer sequences and pick the most consistent set. Inputs: `--reads` (FASTQ, e.g. `/dev/stdin`) and `--primer-sets` (candidate FASTAs). Output: a (primer-set name, score) tuple, e.g. `("neb_vss2a", 0.0)`, or **`"unknown"`** when no candidate separates clearly — and closely related sets (v4 vs v4.1) must both be in the candidate list to be distinguished. Invocation:
  ```
  samtools fastq tests/fixtures/vss2_small.bam \
  | target/release/ampseer --reads /dev/stdin \
    --primer-sets primer_sets/*.fasta
  ```
  Install: **no binary releases**; needs Rust via rustup, then `cargo build --release`. README caveat: **"This program is not yet fully tested."**

### Inferences
- Unknown-scheme failure mode: `ivar trim` **excludes reads with no primers by default** (`-e` opts them back in). Trimming with the *wrong* BED therefore silently discards most reads, or leaves primer-derived bases in place, which injects systematic false alternate alleles at primer-binding sites. Those are exactly the positions that no barcode explains ⇒ a wrong primer scheme will masquerade as a novel lineage. **An abstention layer evaluated on public SRA wastewater data must control for this or its "OOD detections" will largely be primer artefacts.** This is my inference from the iVar flag semantics, not a documented finding — but it is the single biggest validity threat to the project.
- Practical mitigation stack: run `ampseer` to pick the scheme → `freyja ampliconstat --primer <bed>` or `samtools ampliconstats` to confirm the amplicon-depth profile matches → only then trust the demix output. Abstain when the scheme comes back `"unknown"`.
- `freyja variants` is a convenience wrapper; for full control (and to add your own per-position statistics for the OOD layer) run `samtools mpileup -aa -A -d 600000 -B -Q 0 --reference ref.fa trimmed.bam | ivar variants -p out -q 20 -t 0.0 -r ref.fa` yourself and keep the full pileup. Setting iVar `-t 0.0` / Freyja `--varthresh 0.0` (the default) keeps low-frequency alt alleles, which is where novel-lineage signal lives.

### Gaps
- `fasterq-dump` / SRA Toolkit current status and version: **not verified in this pass** (no source consulted). Flag as a gap; the student should check the sra-tools GitHub releases and the bioconda `sra-tools` recipe.
- `fastp` and `trim_galore` current status: **not verified in this pass**.
- `minimap2` vs `bwa mem` recommendation for SARS-CoV-2 amplicon Illumina data: no authoritative source consulted. **UNVERIFIED** — viralrecon's docs would settle it.
- Aquascope's actual tool list, Freyja version pin, and primer-scheme parameters: **not retrieved** (README excerpt truncated, docs site not fetched).
- Which `--primer_set_version` values nf-core/viralrecon accepts: **UNVERIFIED**.
- Whether ARTIC **v5.3.2** exists in quick-lab/primerschemes and at what `{ampliconsize}`: **UNVERIFIED**.

---

## 5. Environment reality on WSL2 Ubuntu

### Takeaway
Everything the project needs installs from **bioconda in one shot** — crucially, **the bioconda `freyja` package depends on `usher`, `ivar` and `samtools`**, so `conda install -c conda-forge -c bioconda freyja` brings `matUtils` along and no Docker is required. The hard constraint is that Freyja shells out with `executable="/bin/bash"`, so WSL2 (or Linux/macOS) is mandatory — native Windows Python will not work.

### Cited Findings
- **bioconda `freyja` 2.0.8-0** dependency list, verbatim from the recipe page: `biopython, click, covar, cvxpy, epiweeks, ivar, joblib, matplotlib-base, numpy, pandas, plotly, pyarrow (>=10.0.1), pysam, python (>=3.7), pyyaml, requests, samtools, seaborn-base, sphinx, sphinx-click, sphinx_rtd_theme, tqdm, usher`. — [bioconda freyja](https://bioconda.github.io/recipes/freyja/README.html)
  **→ `usher` (hence `matUtils`), `ivar` and `samtools` are pulled in automatically.** This resolves the "is there a conda package for matUtils or only Docker?" question: **conda, via the `usher` package.**
  Install commands listed: `conda install freyja`, `conda create -n envname freyja`, `pixi global install freyja`, `pixi add freyja` (after adding `conda-forge` + `bioconda`), container `docker pull quay.io/biocontainers/freyja:<tag>`. The page's "Additional platforms" field is empty, so **linux-64 / osx-64 / noarch coverage is UNVERIFIED** from that page.
- **Freyja install docs**: `conda install -c bioconda freyja`; source build = conda install first for deps, then `git clone https://github.com/andersen-lab/Freyja.git && cd Freyja && pip install -e .`; Docker = `docker pull staphb/freyja` / `docker run --rm -it staphb/freyja [command]`. Python 3 required, **Python 3.7 recommended, tested up to 3.10**. No OS/architecture notes given, **no mamba mentioned**. — [Freyja installation](https://andersen-lab.github.io/Freyja/src/installation.html)
- **UShER/matUtils install options**: (1) bioconda package named **`usher`** into a dedicated env with channels `defaults`, `bioconda`, `conda-forge`; (2) local CMake build from `yatisht/usher` using `install/environment.yml`, plus downloading UCSC's `faToVcf` into `scripts/` (platform-specific binary) and adding `build/` and `scripts/` to PATH; (3) Docker Hub image **`pathogengenomics/usher:latest`**, or build locally from `install/`; (4) installer scripts `install/installMacOS.sh` (macOS ≥10.14) and **`install/installUbuntu.sh`** (Ubuntu ≥20.04, requires sudo). matUtils is included in the UShER installation. **The page does not mention Windows or WSL.** — [UShER Installation](https://usher-wiki.readthedocs.io/en/latest/Installation.html); [matUtils docs](https://usher-wiki.readthedocs.io/en/latest/matUtils.html)
  **→ `install/installUbuntu.sh` is the WSL2-friendly fallback if the conda `usher` package misbehaves.**
- **WSL2-relevant hard dependency:** Freyja runs its matUtils call as `subprocess.run(var_cmd, shell=True, executable="/bin/bash", ...)`. — [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py)
- **`lineagePaths.txt` is written to the process CWD**, not `--outdir` — a real operational gotcha when building many dated barcodes in parallel. — [updates.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/updates.py)
- **Disk, verified figures:** `public-*.all.masked.pb.gz` = 178 MB (2026-12-23) down to 13 MB (2021-05-25); the other dated files are 78–680 MB each and are **not needed**. — [2026/12/23/](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2026/12/23/); [2021/05/25/](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/2021/05/25/)
- **C-WAP's disk requirement** (if used as a baseline): Kraken2 standard DB **~50 GB**, plus conda envs. — [C-WAP](https://github.com/CFSAN-Biostatistics/C-WAP)

### Inferences
- A 200–400 GB disk budget is comfortable: ~2 GB for 20 dated trees, ~50 GB if C-WAP's Kraken2 DB is wanted, leaving plenty for read sets. For a few hundred amplicon read sets, assume roughly 0.5–2 GB per paired Illumina wastewater SRA run compressed, i.e. **~100–600 GB for 300 runs if all are kept** — so stream-and-delete (download → align → keep only BAM/depth/variants TSV, delete FASTQ) is the right pattern. These per-run sizes are my estimate from typical amplicon run depth, **not from a cited source**.
- The GPU is essentially irrelevant to this pipeline — Freyja/cvxpy/CLARABEL, matUtils, minimap2, samtools and iVar are all CPU-only. The GPU is only useful if the abstention layer itself is a learned model.
- WSL2 filesystem caution (inference, not sourced): keep all working data under the Linux filesystem (`/home/...`), not `/mnt/c/...` — cross-filesystem I/O in WSL2 is dramatically slower and will dominate runtime when handling hundreds of BAMs.

### Gaps
- No source explicitly confirms the bioconda `freyja`/`usher` packages work under WSL2 Ubuntu; the inference rests on WSL2 being ordinary linux-64. **UNVERIFIED by any WSL2-specific statement** — neither the Freyja nor the UShER install page mentions Windows or WSL.
- The platform list (linux-64 / osx-64) for bioconda `freyja` and `usher` could not be read off the recipe page.
- Whether UShER/matUtils has known memory ceilings on a 178 MB tree (peak RAM for `matUtils extract -C`) is **not documented on the pages I read** — this is the most likely practical blocker on a 16 GB machine and should be measured empirically before scaling to many dated snapshots.
- Freyja's docs say "tested up to Python 3.10" while bioconda only pins `python >=3.7` — these conflict in spirit; pin 3.10 to be safe. — [Freyja installation](https://andersen-lab.github.io/Freyja/src/installation.html); [bioconda freyja](https://bioconda.github.io/recipes/freyja/README.html)

---

## 6. Existing diagnostics: does anything already report an unexplained fraction?

### Takeaway
**No tool I found reports an "unexplained fraction" or raises a novel-lineage warning.** Freyja's `resid` is the only fit diagnostic, and Freyja's own teaching documentation says it "does not have an easy interpretation." `--relaxedmrca` is *not* about unassigned signal — it is about collapsing indistinguishable lineages. This is a genuine, confirmable gap that the project fills.

### Cited Findings
- **`resid` is Freyja's only fit diagnostic.** Defined as "residual of the weighted least absolute deviation problem"; `-1` indicates a solver error. — [demix docs](https://andersen-lab.github.io/Freyja/src/usage/demix.html). In source, it is `rnorm = cp.norm(A @ x - b, 1).value`, and **nothing in `sample_deconv.py` consumes it further** — no threshold, no warning, no normalisation. — [sample_deconv.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/sample_deconv.py)
- **Third-party teaching material explicitly disclaims interpretability:** the Cambridge Bioinformatics SARS-CoV-2 course describes `resid` as the leftover variation after the model fits lineage frequencies and states it "does not have an easy interpretation." — [Cambridge Bioinformatics: Lineage Abundance](https://cambiotraining.github.io/sars-cov-2-genomics/materials/04-wastewater/02-ww_abundance.html)
- **The known failure mode is unidentifiability, not unexplained signal:** the same course notes that when lineages cannot be told apart from the mutation data, Freyja assigns them **equal frequency**, and that those frequencies are therefore likely inaccurate. — [same]
- **Robustness claim:** Freyja developers report the method is robust to incomplete sequencing coverage, "even for coverage as low as 50-60%." — [same]
- **`--relaxedmrca` is about collapsed clusters, not unassigned signal.** `_cli.py` help: "robust MRCA for outliers (with depth cutoff)", paired with `--relaxedthresh` (0.9), "threshold for the robust MRCA". — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py). Docs for `boot`: "Assign robust MRCA to clusters (used with depth cutoff)". — [boot docs](https://andersen-lab.github.io/Freyja/src/usage/boot.html). It is a *naming* device for `[lineage]-like(num)` groups formed when `--depthcutoff` makes barcodes identical, written to `[output-file]_collapsed_lineages.yml`. — [demix docs](https://andersen-lab.github.io/Freyja/src/usage/demix.html)
- **The closest existing "unassigned" concept in Freyja is in `covariants-assign`, not `demix`**: `--unassigned` with choices **`other` | `drop`**, plus `--max_missing` (default 1, allowed absent lineage mutations within the cluster span) and `--max_extra` (default 0, allowed extra cluster mutations absent from the barcode). This operates on read-level co-occurring mutation sets, not on the deconvolution. — [_cli.py](https://raw.githubusercontent.com/andersen-lab/Freyja/main/freyja/_cli.py)
- **`summarized` has an `Other` bucket**, but it is "abundances summed by WHO designation, with the remainder grouped as 'Other'" — i.e. *known lineages without a WHO label*, **not** unexplained signal. — [demix docs](https://andersen-lab.github.io/Freyja/src/usage/demix.html). Easy to misread; the student must not conflate the two.
- **C-WAP emits a `qc-flags` output** and its README warns to treat composition results with caution when coverage has large gaps or depth is low — the nearest thing to a quality gate in the ecosystem, but it is coverage-based, not fit-based. — [C-WAP](https://github.com/CFSAN-Biostatistics/C-WAP)
- **Freyja does provide a cryptic-variant workflow** (`src/wiki/cryptic_variants.html` in the docs TOC) and the `covariants` / `extract` / `filter` subcommands for read-level analysis — i.e. the recognised current practice for novel-signal hunting is *manual, read-level, covariant-based*, not an automatic residual flag. — [Freyja docs index](https://andersen-lab.github.io/Freyja/)

### Inferences
- The project's contribution is well-positioned and the gap is real: `sum(x) == 1` forces full explanation, `resid` is unnormalised and unthresholded, `boot` CIs capture only count noise, and the one "unassigned" option in the whole CLI (`covariants-assign --unassigned`) lives on a different code path. A normalised residual statistic plus a calibrated abstention threshold, evaluated against dated barcodes, is genuinely new.
- Candidate statistics the project can compute with *zero* new tooling, all available from existing outputs: (a) `resid / sum(log2(depth+1))`; (b) `get_error_rate`-style median alt-frequency at non-defining sites (already in `sample_deconv.py` behind `--autoadapt`); (c) fraction of high-frequency alt alleles at positions absent from every barcode column; (d) `covariants-assign` with `--unassigned drop` and tight `--max_extra 0`, giving the fraction of read-level haplotypes that no barcode lineage can host. (d) is the strongest, because haplotype-level evidence is far harder to explain away as sequencing error than per-site frequencies.
- Because `resid` grows with depth and with covered-site count, **any abstention threshold must be learned per depth/coverage stratum**, or validated against a null of known-in-distribution samples at matched depth. A naive global threshold on raw `resid` will simply flag deep samples.

### Gaps
- I did **not** search the Freyja GitHub issue tracker directly (no issue search was performed in this pass). It is possible an open issue or PR proposes residual reporting or an unexplained-fraction output. **Recommend the student check `github.com/andersen-lab/Freyja/issues` for "residual", "resid", "novel", "unexplained" before claiming novelty.**
- No published benchmark or threshold for `resid` was found anywhere.
- Whether any *other* deconvolution tool (Alcov, kallisto-based `cojac`/`lollipop`, VaQuERo, LCS, etc.) outputs an unexplained fraction was not investigated beyond LolliPop and C-WAP. LolliPop's "robust" regressor and bootstrapping are the closest analogue found, but the README does not describe an unexplained-fraction output. — [LolliPop](https://github.com/cbg-ethz/LolliPop)

---

## Appendix: minimal reproducible recipe implied by the verified findings

Every command below is composed only of flags verified above. Not tested end-to-end — treat as a design, not a tested script.

```bash
# 0. environment (WSL2 Ubuntu). Brings freyja + usher/matUtils + ivar + samtools.
conda create -n freyja -c conda-forge -c bioconda python=3.10 freyja
conda activate freyja
matUtils summary -i /dev/null   # smoke test that matUtils is on PATH

# 1. fetch a dated tree (only the .pb.gz; skip vcf/metadata/taxonium)
D=2023-07-03
curl -O "https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/${D%%-*}/$(echo $D|cut -d- -f2)/$(echo $D|cut -d- -f3)/public-$D.all.masked.pb.gz"
# handle HTTP 404 by walking forward one day

# 2. how many lineages existed as of D
matUtils summary -i public-$D.all.masked.pb.gz -c clades_$D.tsv

# 3. build the time-truncated barcode (run from a clean CWD: lineagePaths.txt lands here)
mkdir -p build_$D && cd build_$D
freyja barcode-build --pb ../public-$D.all.masked.pb.gz --outdir ./bc_$D --format csv --redo
# -> bc_$D/usher_barcodes.csv  (rows=lineages, cols=C14408T-style substitutions, values 0/1)
# -> bc_$D/lineage_mutations.json
# NOTE: --noncl (default True) filters against a TODAY-dated lineages.yml -> leakage risk.
cd ..

# 4. reads -> BAM -> frequencies  (scheme must be known; verify with ampseer first)
minimap2 -ax sr ref.fa r1.fq.gz r2.fq.gz | samtools sort -o raw.bam
ivar trim -i raw.bam -b primer.bed -p trimmed -e -q 20 -s 4 -m 30
samtools sort -o trimmed.sorted.bam trimmed.bam
freyja variants trimmed.sorted.bam --variants s.variants.tsv --depths s.depth --ref ref.fa --varthresh 0.0
# equivalently, for full control:
#   samtools mpileup -aa -A -d 600000 -B -Q 0 --reference ref.fa trimmed.sorted.bam \
#     | ivar variants -p s -q 20 -t 0.0 -r ref.fa
#   samtools mpileup -aa -A -d 600000 -Q 20 -q 0 -B -f ref.fa trimmed.sorted.bam | cut -f1-4 > s.depth

# 5. deconvolve against the TIME-TRUNCATED barcode
freyja demix s.variants.tsv s.depth --barcodes build_$D/bc_$D/usher_barcodes.csv \
    --output demix/$sample.tsv --eps 1e-3 --covcut 10
# -> tall TSV: summarized / lineages / abundances / resid / coverage / pathogen / barcode_version / freyja_version

freyja boot s.variants.tsv s.depth --barcodes build_$D/bc_$D/usher_barcodes.csv \
    --nb 500 --nt 4 --bootseed 0 --rawboots --output_base boot/$sample
# -> boot/$sample_lineages.csv, _summarized.csv (pctiles .025 .05 .25 .5 .75 .95 .975),
#    plus _lineages_boot.csv, _summarized_boot.csv

freyja aggregate demix/ --output aggregated_result.tsv   # one row per demix file
```
