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

| Scorer | Realised rate | 95% CI (between-repetition) | |
|---|---|---|---|
| Untrained (orphan) | 0.1072 | [0.0882, 0.1263] | on target |
| Learned | 0.0239 | [0.0000, 0.0478] | conservative |

**The interval here was computed wrongly until 2026-12-26.** The script pooled
1,800 clean samples and applied a Wilson interval, but the samples are
*clustered*: all 150 in a repetition share one calibration set, so they are not
independent. That reported [0.1002, 0.1220] around 0.1106 — an interval that
appears to exclude alpha and would have been written up as a violation.
Treating the repetition as the unit of replication, which is right because the
guarantee is marginal over calibration draws, gives [0.094, 0.127], which does
not. The script now prints both and labels the naive one.

The untrained scorer sits on target. The learned one spends 2% of the error
budget it was given, and the reason is a failure worth stating plainly.

**A conformal score must vary within the clean class.** All 100 clean
calibration samples receive an *identical* learned score. The first diagnosis
was that `predict_proba` underflowed to 0.0; moving to the decision-function
scale disproved it, because the scores stayed identical at -11.282. The actual
cause is that the task became separable once the barcode was realistic, and a
depth-3 boosted ensemble on a separable problem routes every clean sample to
one leaf.

With all calibration scores tied, a clean sample at that value gets
`p = (1 + 100)/101 = 1.0` and never abstains, while anything else gets
`p ~ 0.0099` and always does. Conformal abstention silently degenerates into a
hard threshold and `alpha` stops doing anything. Nothing fails: the guarantee
still holds, it simply stops meaning anything. `ExcessScorer` is continuous by
construction and is the one to use; `test_excess_scorer_gives_a_graded_calibration_set`
pins that property.

Note also the spread *between* repetitions for the untrained scorer (0.073 to
0.140): the guarantee is marginal over calibration draws, not conditional on
one. With 300 calibration points a single deployment can sit off alpha, which
belongs in the paper rather than in a footnote.

**The guarantee holds within a regime.** A new sewershed, primer scheme or
platform breaks exchangeability, so `ConformalAbstainer` keeps calibration sets
per named regime and raises on an uncalibrated one rather than silently
borrowing the wrong reference distribution.

---

## Calibrating the simulator against a real barcode

The simulator was rebuilt on 2026-12-26 after a real UShER barcode (dated
2022-06-01, 3,812 mutations x 1,487 lineages) showed it was not generating
anything like one. Reproduce with:

```bash
python scripts/compare_real_vs_synthetic.py --barcode data/barcodes/2022-06-01/usher_barcodes.csv
```

| | real UShER | **new** | old |
|---|---|---|---|
| mutations per lineage | 21.7 | **24.2** | 1,347 |
| density | 0.0057 | **0.0063** | 0.3534 |
| sites private to one lineage | 62.4% | **64.4%** | 0% |
| median pairwise coherence | 0.2578 | **0.1936** | 0.9914 |
| max pairwise coherence | 0.9927 | **0.9948** | 0.9993 |
| lineages with a >=0.99 twin | 2.2% | **1.3%** | 100% |
| lineages that are a strict subset | 15.1% | **11.8%** | — |

**What was wrong.** The root was seeded with `shared_fraction` (0.35) of *all*
mutations and every descendant inherited them, pinning density near 0.35 at
every size and making essentially every lineage a near-duplicate of every
other. A real root carries no mutations.

**What fixed it.** Sites are split into a private pool (62%, matching the
measurement) and a shared pool spread along tree edges; private sites are
assigned explicitly rather than left to emerge, which an intermediate revision
showed does not work (17% private against a real 62%). Exact duplicate columns
are broken, since two lineages with identical barcodes are indistinguishable
even in principle. Saltation events reproduce the bimodality Omicron created,
and deliberate twins are placed on the *deepest* lineage — a twin on a
20-mutation parent reaches only 20/sqrt(20·21) = 0.976, whereas `BA.4`/`BA.4.1`
at 68 and 69 mutations reach 0.9927.

**What still does not match, and will not be tuned away.** The per-lineage
distribution is too tight: real p25/p50/p90 is 9/14/55 against 15/21/38 here,
because the real bimodality is sharper than two saltations produce. Median
coherence runs low (0.194 against 0.258).

**A limit no parameter fixes.** Density is approximately
`median_depth / n_lineages`. Real data reaches 0.0057 with 1,487 lineages at
median depth ~5.5; a 40-lineage barcode at realistic depth sits near 0.13 and
*cannot* be made as sparse without being implausibly shallow. Scale-free
structure is matched at any size; density is not, below a few hundred lineages.
Use a real barcode via `read_barcode()` for anything being reported.

## Headline numbers from the demo

Re-measured 2026-12-26 under the **hard** regime, which is now the default.
Evidence: `results/benchmark_regimes.txt`. Reproduce with
`python scripts/demo.py --regime hard|hard_ont|easy`.

| | easy (old default) | **hard** | hard_ont |
|---|---|---|---|
| novel lineage holds | 2–30% | **0.5–5%** | 0.5–5% |
| depth | 500 | **100** | 150 |
| platform | Illumina | **Illumina** | ONT |
| orphan (untrained) AUROC | 0.933 | **0.566** | 0.495 |
| learned AUROC | 0.989 | **0.911** | 0.902 |
| detection rate | 0.977 | **0.803** | 0.722 |
| false abstention (alpha 0.10) | 0.000 | **0.079** | 0.062 |
| risk reduction | +0.130 | **+0.005** | +0.005 |
| distinct calibration scores | **1 of 100** | 100 of 100 | 100 of 100 |

**Why the default changed.** On the easy regime the untrained one-line
statistic scores 0.933 against the model's 0.989, so nothing distinguishes
methods; permutation importance put +0.512 on a single feature and *exactly*
0.000 on all 24 others. Worse, the model separated the classes so completely
that all 100 clean calibration scores collapsed to one value, which silently
turns conformal abstention into a hard threshold and makes `alpha` inert. On
the hard regime importance spreads over six features, the untrained statistic
falls to chance, and the calibration set grades properly.

**Abstention stops buying accuracy in the regime that matters.** Risk
reduction falls from +0.130 to +0.005 — 9% of baseline risk. This is not a
detector failure but a property of the regime: a lineage at 0.5–5% barely
perturbs the fit, so there is little error available to remove. The value of
abstaining here is *flagging* a novel lineage for an analyst, not improving
the abundance estimates of the samples it keeps. Those are two different
claims and the second must not be used to argue the first. The demo now says
so on every run.

---

## A leak that made the benchmark look good

Found 2026-12-26 while hardening the benchmark, and worth recording because
nothing failed when it was there.

The simulator built a clean sample's reference from the **full** barcode and a
novel sample's from a barcode with the novel column **removed**:

```python
reference = self.barcode
if novel_names:
    reference = reference.drop_lineages(novel_names)   # only for novel samples
```

Every barcode site therefore belonged to some reference lineage in a clean
sample, so a clean sample had no orphan sites at all and
`orphan_combined_log10p` was *structurally exactly 0* for every one of them.
A novel sample had orphan sites whether or not its lineage was abundant enough
to see. The detector was reading "was a column dropped" — a property of the
experimental setup, not of the sample.

**How it showed up.** Detection sat flat at 0.89–0.90 across a 50× abundance
range, including a band where the novel lineage contributed 0.5 expected alt
reads per site. Aggregate AUROC cannot reveal this; the limit-of-detection
curve can, and a flat curve is the signature. It leaked hardest on ONT, where
a 2% error rate puts the most spurious reads on those sites.

**The fix.** A clean sample now also loses a column — a decoy drawn from
lineages absent from the mixture, so its true abundance is zero and the fit is
unaffected, but the orphan-site structure matches. Detection then became
monotone in the evidence available, which is what it should always have been:

| expected alt reads / site | 0.5 | 1.1 | 2.3 | 5.0 | 11.6 | 25.8 |
|---|---|---|---|---|---|---|
| detection, before fix | 0.90 | 0.90 | 0.93 | 1.00 | 0.96 | 0.96 |
| detection, after fix | 0.09 | 0.17 | 0.44 | 0.84 | 0.93 | 0.94 |

Below one read per site detection now sits at the false-abstention floor.
Note that pooling across a lineage's ~20 private sites is legitimate and is
the method's whole point — a lineage at 1% produces no striking site, only
many slightly elevated ones. The test is not whether detection is high at low
per-site evidence, but whether it *falls* as that evidence falls.

`test_clean_and_novel_samples_lose_the_same_reference_columns` pins this.

**Two smaller bugs found alongside it.** `estimate_error_rate` was exported,
documented as adapting the error floor per sample, and **never called** — the
pipeline always used a hard-coded 0.002, so ONT data was tested against an
Illumina error floor ten times too low. It is now wired in, and its candidate
set no longer depends on barcode rows that no lineage carries, of which a
barcode has none. And `detection_by_abundance` hard-coded depth and
`perturb_novel`, so the limit-of-detection table reported the easy regime
whatever the caller ran: every band read 1.00 while the headline detection
rate for the same model was 0.789.

---

## The site

**https://lexanderous.github.io/freyja-abstain/**

`site/` is a static, dependency-free page covering the method, the benchmark,
the leak and the audit, with every chart drawn from measured data. It is
published from `site/` by `.github/workflows/pages.yml`, which refuses to
deploy if either JSON data file is missing or unparseable.

```bash
PYTHONPATH=src python scripts/export_site_data.py   # regenerate site/data/
python -m http.server 8731 --directory site         # then open localhost:8731
```

It must be served over HTTP rather than opened from disk, because it loads its
figures with `fetch`. There are no hard-coded measurements in the page: if a
number is not in `site/data/*.json` it is not shown, and `export_site_data.py`
rebuilds those files from the real dated barcode and the simulator.

The barcode panels draw real matrix cells. An earlier version of that chart
generated a plausible-looking matrix from a density parameter, which is
precisely the kind of thing this project exists to catch.

---

## Auditing the features for leaks

After the reference-column leak, the obvious question is whether anything else
is reading the setup. `scripts/audit_leaks.py` is the standing check; output in
`results/leak_audit.txt`. Three audits, each answering a different question.

**1. The zero-abundance null.** Give the novel lineage an abundance of ~0. The
label is still 1, the reference still loses its column, the perturbation still
happens -- but the lineage contributes no reads, so the two classes are
exchangeable. Any feature that still separates them is reading the setup. This
is the test that would have caught the original leak, where
`orphan_combined_log10p` was structurally 0 for every clean sample.

All 25 features pass, on both the hard and hard_ont regimes. A positive
control at 5% abundance fires 16 features up to AUROC 0.970, so the test has
power rather than being merely insensitive.

One caveat on reading it: `median_depth` cleared the Bonferroni band on one
regime at AUROC 0.563, with the band at exactly 0.063. Across 8 seeds it
averaged 0.513 and ran 0.470-0.562, so that was the extreme of eight and not a
leak. A single marginal hit among 25 features is what noise looks like; check
it across seeds before believing it.

**2. Is the perturbation itself the tell?** The novel lineage is a real column
with `k` mutations added and removed, which could produce patterns no real
lineage would have. Detection at a fixed 3% abundance is flat in `k` -- 0.86,
0.87, 0.88, 0.79 for k = 0, 1, 3, 6 -- and `k = 0`, which holds out a real
unmodified lineage, matches the rest. The perturbation is not the signal.

**3. Does any of it transfer to another barcode?** The scorer is trained and
evaluated on the same 40 lineages. If it memorised them, nothing here means
anything for a real barcode.

| evaluation barcode | AUROC | detection | false abstention | recalibrated |
|---|---|---|---|---|
| same (40 lineages) | 0.886 | 0.81 | 0.087 | 0.105 |
| new, 40 lineages | 0.896 | 0.80 | 0.057 | 0.066 |
| new, 150 lineages | 0.864 | 0.75 | **0.190** | 0.088 |
| new, 300 lineages | 0.886 | 0.86 | **0.252** | 0.142 |

**The scorer transfers; the conformal threshold does not.** AUROC and detection
hold up on barcodes the model never saw, so the 25 features are genuinely
barcode-agnostic rather than memorised. But reusing a calibration set across a
barcode change runs at two to three times the false-abstention budget, and the
damage scales with how much the barcode grew. Confirmed over 5 seeds per size:
0.094 at 40 lineages, 0.196 at 150, 0.288 at 300, against an alpha of 0.10.

This is operationally serious rather than academic, because the real barcode is
rebuilt every time the phylogeny is updated. **The barcode is now part of the
conformal regime**: `Barcode.fingerprint` is keyed into the regime string, so
reusing calibration across a barcode change raises instead of silently
degrading. `allow_barcode_mismatch=True` exists for auditing the transfer
deliberately, which is how the table above was produced.

Still open: at 300 lineages even recalibration leaves the rate at 0.142. The
0.10 budget is not recovered merely by recalibrating, which suggests the clean
score distribution gets heavier-tailed as the barcode grows. That needs
measuring on the real 1,487-lineage barcode before any deployment claim.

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
