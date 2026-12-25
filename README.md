# wwabstain — deconvolution that knows when it cannot answer

Wastewater sequencing estimates which pathogen lineages are circulating by
fitting observed mutation frequencies to a reference matrix of lineage
"barcodes". When a lineage that is **not in the reference** is present — the
exact situation surveillance exists to catch — the fit does not fail loudly. It
redistributes the unexplained signal across known lineages and reports a
confident, wrong answer.

This package adds the missing output: *I am seeing something I do not have a
reference for, and here are the mutations that say so.*

Status: **working research prototype on simulated data.** 26 tests pass. No
real reads have been processed yet.

```bash
pip install -e ".[all]"
PYTHONPATH=src python scripts/demo.py --fast
PYTHONPATH=src python scripts/check_conformal.py
PYTHONPATH=src python -m pytest tests -q
```

---

## Why this is a real gap, not an assumed one

Freyja's optimisation was read directly from its source (`sample_deconv.py`,
v2.0.8):

```python
dep = np.log2(depths + 1)
A = (df_barcodes * dep).T
b = mix * dep
cost = cp.norm(A @ x - b, 1)
constraints = [cp.sum(x) == 1, x >= 0]
```

Two consequences follow, and together they are the whole justification:

1. **`sum(x) == 1` is an equality.** The model structurally cannot express
   unexplained mass. There is no slack variable for "none of the above".
2. **A residual is computed and nothing consumes it.** `resid` is returned,
   depth-weighted and unnormalised, so it is not comparable between samples of
   different depth or coverage. A single threshold on it cannot work across a
   surveillance programme.

The sharpest evidence is Sutcliffe et al., *Microbial Genomics* 10(5), 2024
(DOI 10.1099/mgen.0.001249), the one benchmark that deliberately inserts an
unknown lineage. Adding it increased RMSE across every tool, and Freyja
specifically **"placed the synthetic lineage near the root as a deep-branching
'B' lineage"** — it silently mislabels rather than flags.

## Prior art: read this before claiming novelty

**The residual-based detector is already published.** WEPP (Gangwar et al.,
*PLOS Computational Biology* 22(3):e1014124, 30 March 2026, MIT-licensed) places
wastewater reads on UShER trees, extends Freyja's deconvolution, flags alleles
about 2 SD from the mean observed-minus-predicted difference, and calls them
"Unaccounted Alleles" — explicitly as early indicators of novel variants. The
de-novo reconstruction moonshot has also been attempted once, by NMF across
samples (Ellmen et al., *Scientific Reports* 14:20273, 2024). And Freyja 2
already covers Mpox, influenza A/H5N1 and Zika, so multi-pathogen coverage is
not a differentiator either.

So "detect novelty from the residual" is taken. What is not taken:

1. **A null model.** WEPP's 2-SD threshold has no null distribution and ignores
   depth-dependent noise. Allele-frequency noise is binomial, hence
   signal-dependent, and the hyperspectral-anomaly literature documents exactly
   how signal-dependent noise destroys the constant-false-alarm property of
   such thresholds. `excess.py` is a correct null for a depth-weighted fit.
2. **Abstention with an error guarantee.** No wastewater tool abstains. Freyja 2
   reports no confidence intervals for lineage prevalence at all; WEPP reports
   "Uncertain Haplotypes" with no formal mechanism. Selective prediction and
   risk-coverage analysis have never been applied in this field.
3. **Conformal inference on the simplex.** One paper exists, specific to
   Dirichlet regression. Nobody has conformalised a simplex-constrained LAD
   deconvolution. State the caveat up front: wastewater is a trending time
   series, so plain split-conformal exchangeability fails across time.
4. **An identifiability condition.** No result bounds the error for constrained
   LAD with an omitted atom. The provable short result available: achievable
   residual is lower-bounded by the unknown lineage's L1 distance to the convex
   hull of known barcodes, scaled by its abundance — which also states the
   blind spot honestly, since a lineage near the hull is undetectable at any
   abundance.
5. **Lead time against Pango designation date.** Every published lead-time
   figure benchmarks against *clinical* detection, not designation.

The honest framing is therefore **calibration and abstention, not detection** —
and WEPP becomes the baseline to beat rather than a competitor to avoid.
"Unknown content" precedent should also be cited from transcriptomics, where
EPIC and quanTIseq estimate an uncharacterised fraction; the difference to claim
is that those are free slack parameters with no error guarantee.

---

## What is implemented

| Module | What it does |
|---|---|
| `barcode.py` | Barcode matrices, time-truncated references, depth weighting (`log2` matches Freyja; `sqrt` is the statistically motivated ablation), mutual coherence |
| `deconvolve.py` | Weighted LAD as an exact linear program, plus L2 and penalised comparators, plus **identifiability ranges** |
| `simulate.py` | Mixtures with **held-out lineages**, blocky amplicon dropout, over-dispersed depth, platform error models |
| `residual.py` | 17 residual-geometry features and a human-readable reason string |
| `excess.py` | Depth-aware binomial excess tests, Benjamini-Hochberg, Fisher aggregation over orphan sites |
| `ood.py` | Scorers (naive, principled, learned), **split-conformal abstention**, conformal abundance intervals |
| `evaluate.py` | RRMSE, L1, detection PR, AUROC, calibration, risk-coverage, lead time |
| `pipeline.py` | End-to-end training, evaluation, limit-of-detection curve |

### Identifiability ranges, not just point estimates

Real barcodes are highly degenerate — the synthetic barcode in the demo has
mutual coherence above 0.99. When two lineages differ by one or two mutations,
their abundance split is close to unidentifiable from any single sample.
`abundance_identifiability` re-solves the LP to report the range of abundances
that explain the data essentially as well. A lineage whose range spans
`[0.0, 0.6]` is not "estimated at 0.3", and printing `0.3` without saying so
misleads the user.

---

## Two findings the code produced about itself

**1. A fixed frequency threshold cannot do this job.** The first version scored
novelty by counting sites above 20% frequency that no reference lineage
carries. The limit-of-detection curve showed that feature was identically zero
below 10% novel abundance — obvious in hindsight, since a lineage at 2%
contributes about 2% frequency at its private sites. But 2% is precisely the
abundance worth detecting; by the time a lineage is a third of the sample,
clinical sequencing has already named it.

The fix was to stop thresholding frequencies and start testing counts. At depth
500 with a 0.2% error floor, 10 alt reads where the fit predicts 1 is a
one-in-ten-thousand event; the same frequency at depth 30 is one read and means
nothing. Evidence is then aggregated across orphan sites with Fisher's method,
because a lineage at 2% does not produce one striking site — it produces twenty
mildly surprising ones, all at the sites nothing in the reference covers.

**2. L1 robustness was over-claimed, and a test caught it.** A test asserting
that the LAD fit tolerates a corrupted site *failed*. On a six-site barcode, one
bad site is a sixth of the evidence, well past L1's breakdown fraction. The
claim holds for a small *fraction* of corrupted sites, not for any single one.
Both the honest version and the breakdown case are now pinned by tests, and the
caveat is in the module docstring.

---

## The conformal guarantee, measured

Split-conformal novelty detection converts a raw score into a p-value against
calibration samples known to contain no unseen lineage:

    p = (1 + #{calibration scores >= s}) / (n + 1)

Abstain when `p <= alpha`. Under exchangeability this bounds the false
abstention rate at alpha in finite samples, with no distributional assumption —
the only honest way to set a threshold when training data are simulated and
deployment data are not.

Measured over 12 repetitions, 1,800 clean samples, alpha = 0.10:

| Scorer | Realised rate | 95% Wilson interval |
|---|---|---|
| Untrained | 0.1106 | [0.0969, 0.1259] |
| Learned | 0.1094 | [0.0958, 0.1247] |

Both straddle the target. Note the spread *between* repetitions (0.040 to
0.173): the guarantee is marginal over calibration draws, not conditional on
one. With 300 calibration points a single deployment can sit well off alpha,
which belongs in the paper rather than in a footnote.

**The guarantee holds within a regime.** A new sewershed, primer scheme or
platform breaks exchangeability, so `ConformalAbstainer` keeps calibration sets
per named regime and raises on an uncalibrated one rather than silently
borrowing the wrong reference distribution.

---

## The simulator does not resemble a real barcode

Measured 2026-12-26 against a real UShER barcode built from the dated
2022-06-01 snapshot (3,812 mutations x 1,487 lineages). Reproduce with:

```bash
python scripts/compare_real_vs_synthetic.py --barcode data/barcodes/2022-06-01/usher_barcodes.csv
```

| | real UShER | `synthetic_barcode()` |
|---|---|---|
| mutations per lineage | 21.7 | 1,347.2 |
| density | 0.0057 | 0.3534 (**62x denser**) |
| median pairwise coherence | 0.2578 | 0.9914 |
| max pairwise coherence | 0.9927 | 0.9993 |
| lineages with a >=0.99 twin | 2.2% | 100% |

Comparing only the maxima would suggest the two are equally hard — both sit
near 0.99. That is an artefact of taking an extreme over ~10^6 pairs. The
distributions are not the same shape:

- **Real**: mostly well separated, with a thin, hard tail. The worst pairs are
  phylogenetic parent/child differing by exactly one mutation — `BA.4`/`BA.4.1`
  (68 and 69 mutations, 68 shared), `BA.2.40`/`BA.2.40.1`, `BA.2.9`/`BA.2.9.2`.
- **Synthetic**: uniformly degenerate. Essentially every lineage is a
  near-duplicate of every other, at every scale tested from 30x250 upward.

So the synthetic problem is not a harder version of the real one, it is a
**different** problem, and numbers measured on it cannot be assumed to transfer
in either direction. Abundance estimation is pessimised, since real lineages
are mostly distinguishable and synthetic ones are not. Novelty detection may be
flattered *or* harmed and the sign is not knowable from this measure alone: a
dense dictionary can explain almost any mutation pattern as some combination of
lineages, which should make unexplained signal harder to see, but the novel
profiles were generated by perturbing that same dense structure, so the two
effects are confounded.

**Consequence for the numbers below: treat them as evidence that the machinery
runs end to end and that the conformal guarantee holds, not as estimates of
real-world performance.** Before any further selective-prediction claim,
`synthetic_barcode()` needs to match real sparsity (~20 mutations per lineage,
independent of `n_mutations`) and reproduce the real failure mode — a child
lineage adding one mutation to its parent — instead of uniform near-duplication.

This was found by building a real barcode and comparing, which is the only
reason it is a known limitation rather than an unexamined assumption underneath
a write-up.

## Headline numbers from the demo (simulated, 40 lineages, 320 sites)

```
novelty AUROC                  : 0.908
detection rate (novel present) : 0.820
RRMSE, all samples             : 0.172
RRMSE, reported samples only   : 0.067
error reduction from abstaining: +0.106
```

`risk_reduction` is the number that decides whether the method is useful. A
high AUROC with no risk reduction means the detector is flagging the wrong
samples, and the demo warns loudly if that happens.

**The untrained scorer beat the learned one** (AUROC 0.979 vs 0.965). If that
holds up, report the statistic as the method. A one-line statistic that works
is a better result than a model that merely matches it.

---

## Three things to verify in week 1

1. **`matUtils extract -C` peak RAM on a 178 MB tree.** Undocumented, and the
   likely blocker on a 16 GB machine. Test `matUtils summary -i` on a gzipped
   `.pb.gz` first — Freyja passes one in compressed, so it should work, but
   confirm. Also test whether the 4.8 MB `lineageTree.<date>.pb` can substitute
   for the 178 MB tree; if so, the whole snapshot archive becomes trivial.
2. **Two leakage traps in the barcode build.** Freyja's `--noncl` defaults to
   filtering against a lineage hierarchy downloaded *today*, so building a 2022
   barcode leaks 2026 curation; use dated hierarchy snapshots or
   `--pathogen manual`. And `lineagePaths.txt` is written to the process working
   directory, not `--outdir`, so parallel dated builds clobber each other.
3. **Primer scheme inference.** `ivar trim` excludes reads with no primers by
   default. A wrong primer BED silently drops most reads or leaves primer bases
   in, creating false alt alleles at primer-binding sites — positions no barcode
   explains. **A wrong primer scheme looks exactly like a novel lineage.** This
   is the single biggest validity threat to the study. Run `ampseer` to infer
   the scheme and abstain when it returns `unknown`.

---

## What changed in the data picture

Verified live against the ENA and NCBI APIs:

- **The India data-scarcity worry was wrong.** About 3,675 Indian wastewater
  runs across eleven BioProjects, not two. `PRJNA1110039` alone is 556 runs
  (497 ONT, 59 Illumina), June 2022 to May 2023 with no missing dates.
  `PRJNA1260696` (CSIR-CCMB, 946 runs) has **18 named sites** across four
  cities. The missing Bengaluru accession is `PRJNA916712` (303 runs).
- **Real ground truth exists.** `PRJNA1031245` is a gold-standard set of 252 ONT
  amplicon runs of **synthetic mixtures of known composition spiked into real
  wastewater matrix**. That removes the "validated only on my own simulator"
  objection, and a separate published in-silico benchmark explicitly includes a
  synthetic novel lineage.
- **A new risk replaced the old one.** The India *clinical* comparison arm is
  nearly empty without GISAID: the UShER public metadata holds 3,141 India rows
  in total, and only 442 for 2022, 181 for 2023 and 5 for 2024 — almost nothing
  in the window the wastewater covers. Three routes out: reframe the India arm
  as discovery rather than validation and make the asymmetry the story; assemble
  INSACOG clinical runs (a different governance category); or move clinical
  validation to Switzerland, where 3,183 wastewater runs sit alongside ~150,579
  public clinical sequences.
- **De-duplicate before splitting.** Five CSIR-NCL projects have overlapping
  date ranges; collapse on `sample_accession` and `(site, date)` or temporal
  leakage enters through the back door.
- **Licences to respect.** Pango designation dates are recoverable from commit
  messages and 224 dated releases, but `pango-designation` is CC BY-NC 4.0,
  which constrains redistributing any derived date table.
- **Governance is not cleared.** Public-domain anonymous data looks like
  less-than-minimal risk and the DPDP Act reaches only personal data, but the
  primary ICMR text was not read and DBT/RCGM was not checked at all. File a
  one-page ethics-committee exemption request rather than assume one.

---

## Getting the bioinformatics stack running

Everything in this repository currently runs on simulated data. To reach real
reads you need the Linux toolchain, which is a hard requirement rather than a
preference: `usher`/`matUtils`, `ivar`, `samtools` and `minimap2` have no
Windows conda builds, and Freyja shells out with
`subprocess.run(..., executable="/bin/bash")`.

See **[docs/setup.md](docs/setup.md)**. In short:

```bash
bash scripts/setup_wsl.sh            # Miniforge + environment.yml, then verifies every tool runs
bash scripts/fetch_usher_snapshot.sh 2022-06-01
bash scripts/build_barcode.sh 2022-06-01
```

The fetch and build scripts exist to handle three traps that produce **no error
message** when they bite:

- Analysing a 2022 sample against today's UShER tree answers a much easier
  question, because today's tree already contains the lineage being
  "discovered". Dated snapshots are not optional.
- `lineagePaths.txt` is written to the process working directory rather than
  `--outdir`, so parallel dated builds silently clobber each other.
- Freyja's non-classical lineage filter downloads `lineages.yml` at run time,
  applying present-day curation to a dated reference. **This one is not fully
  closed** — the build records `"leakage_free_confirmed": false` until the flag
  polarity is checked by hand against your installed version.

URL pattern verified 2026-12-25: `2021-05-25` → 13 MB, `2022-06-01` → 102 MB,
`2026-12-23` → 178 MB, and the known-missing `2021-05-13` correctly 404s.

## Repository layout

```
src/wwabstain/      the package
  barcode.py        barcode matrices, time-truncated references, depth weighting
  deconvolve.py     weighted LAD as a linear program, comparators, identifiability
  simulate.py       mixtures with held-out lineages, dropout, over-dispersed depth
  residual.py       residual-geometry features
  excess.py         depth-aware binomial excess tests, BH, Fisher aggregation
  ood.py            novelty scorers, split-conformal abstention, intervals
  evaluate.py       RRMSE, detection PR, calibration, risk-coverage, lead time
  pipeline.py       end-to-end training, evaluation, limit-of-detection curve
  io.py             readers for real barcodes, iVar variants, depths, demix output
manifests/          which accessions to fetch, and the traps in each
docs/research/      the research notes behind the design, with citations
scripts/            demo.py and check_conformal.py
results/            small text summaries, regenerated by the scripts
tests/              40 tests
```

`data/` is gitignored. UShER trees run to about 178 MB each and read sets to
tens of gigabytes, so the corpus is reproduced by fetching from the manifests
rather than by cloning.

## A note on the loaders

`io.py` validates rather than assumes. The barcode and `freyja demix` formats
were read from Freyja's own source and are implemented with confidence. The
iVar and depth-file column names were **not** independently confirmed, so those
loaders resolve every required column up front and raise with the real header
when any is missing, naming all of them at once.

That strictness is deliberate. Picking the wrong column produces a
plausible-looking frequency table and a quietly wrong abundance vector three
modules later, with no downstream metric capable of revealing it — which is the
worst failure mode available to a project whose entire claim is about knowing
when it cannot answer. Two tests exist purely to assert that bad files are
*refused*.

## Honest limitations

- Every number above comes from a simulator whose error model is an assumption,
  not a measurement. Dropout rate, depth dispersion and platform error rates all
  need calibrating against real runs.
- The barcode is synthetic. Real barcodes are larger, sparser and more
  degenerate, and must be built from a dated phylogeny.
- The scorer is trained and evaluated on the same simulator. Only real reads
  test whether the residual features generalise, which is what `PRJNA1031245`
  is for.
- The error floor is the most consequential nuisance parameter in the method.
  Too low and every clean sample looks novel; too high and a real low-abundance
  lineage is dismissed. `estimate_error_rate` adapts it per sample but is biased
  upward when a genuine unseen lineage is present — conservative in exactly the
  case the method targets.
- Conformal abundance intervals are marginally valid, not conditionally valid. A
  false-positive lineage can still carry a tight interval, as the demo shows.
- The loaders for real barcodes and real reads are not written. Formats are
  documented from source, but no real file has been parsed.

## Licence

MIT.
