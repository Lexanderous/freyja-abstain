# Manifests

The repository holds manifests, not data. Read sets run to tens of gigabytes
and UShER trees are about 178 MB each, so `data/` is gitignored and the corpus
is reproduced by fetching from these accession lists.

## Files

| File | What it lists |
|---|---|
| `india_wastewater.tsv` | Indian SARS-CoV-2 wastewater BioProjects, about 3,484 runs across seven projects |
| `global_wastewater.tsv` | Global projects, the ground-truth set, and the platform-shift and holdout candidates |

## Three things that will bite you if ignored

**1. Never size a download from NCBI's run count.** Where both archives were
queried, NCBI's `esearch db=sra&term=<ACC>[BioProject]` was inflated by up to
eight times, and for `PRJNA757291` it wrongly reported zero when ENA returns
3,015 runs. Query ENA's portal API and use that:

```
https://www.ebi.ac.uk/ena/portal/api/filereport?accession=<ACC>&result=read_run&fields=run_accession,sample_accession,collection_date,instrument_platform,library_strategy,base_count,country&format=tsv
```

The cause of the disagreement was not diagnosed. Treat it as an open question,
and reconcile per project before committing disk.

**2. Library strategy is not uniform, and pooling across it is a silent error.**
Deconvolution assumes tiled amplicon coverage. The largest project
(`PRJNA839090`) is registered WGS, the Swiss set is WGA, and Rothman mixes
Targeted-Capture, RNA-Seq and AMPLICON. This is a free protocol-shift
experiment if handled deliberately, and a corrupted benchmark if not.

**3. Dates are not trustworthy and date bugs leak silently.** `PRJNA907019`
has a minimum collection date of `2014-08-01` — six years before the pandemic —
and a maximum that is the literal string `not provided`. A bogus 2014 date
placed in a training fold leaks a 2023 sample into the past, and no downstream
metric will reveal it. Validate every date against a plausible window before
building temporal splits, and fail loudly rather than coercing.

Related: five CSIR-NCL Indian projects have overlapping date ranges. Collapse
on `sample_accession` and on `(site, date)` before splitting, or the same
sample appears in both train and test.

## On the India clinical comparison arm

The original evaluation plan assumed the Indian wastewater results could be
checked against what clinical sequencing saw in the same geography and window.
That assumption does not survive contact with the data. Counted directly from
the downloaded UShER public metadata (139 MB, 8,473,890 rows), India has
**3,141 rows in total**: 1,082 for 2020, 1,431 for 2021, 442 for 2022, 181 for
2023 and 5 for 2024. For comparison, the USA has about 3.5 million and England
about 2.4 million. There is essentially nothing in the exact window the Indian
wastewater covers, and this is without GISAID, whose terms the project
deliberately avoids.

Three ways forward, in the order they should be considered:

1. **Reframe the India arm as discovery rather than validation**, and make the
   asymmetry itself the finding: wastewater is the only signal available for
   most of the Indian window, which is precisely why an honest
   "I cannot answer" output matters more there than in a well-sequenced
   setting.
2. **Move clinical validation to Switzerland**, where 3,183 wastewater runs sit
   alongside roughly 150,579 public clinical sequences. Validate the method
   there, then apply it to India.
3. **Assemble the Indian clinical reads yourself** from INSACOG submissions.
   Note this sits in a different governance category from analysing public
   wastewater reads and would need to be covered explicitly in any ethics
   submission.

Option 2 then 1 is the recommended pairing: validate where ground truth exists,
apply where it does not, and be explicit about which is which.

## Pango designation dates

`lineage_notes.txt` carries only lineage and description, with no date. Dates
are recoverable two ways: the commit messages on that file read literally
`Designate XHL (...)` with ISO timestamps, and there are 224 dated releases
going back to 2021-02-11. No ready-made designation-date table was found.

**Licence constraint:** `cov-lineages/pango-designation` is CC BY-NC 4.0.
GitHub's API misreports this as `NOASSERTION`. The non-commercial clause
constrains redistributing any derived date table, so generate it from the
upstream repository at build time rather than committing it here.

## Governance

Not cleared, and this should not be read as reassurance. Public-domain
anonymous data appears to fall under ICMR's "less than minimal risk" category,
and the DPDP Act 2023 reaches only personal data, with anonymised and
non-personal data outside its scope. However, every ICMR source reachable was
an institutional SOP quoting the guidelines rather than the primary text, and
nothing on DBT or RCGM rules was checked at all — that question is unanswered,
not answered favourably.

Recommendation: file a one-page institutional ethics committee exemption
request rather than assume one. It costs a week and removes the question
permanently.
