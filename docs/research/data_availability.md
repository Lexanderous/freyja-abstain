# Wastewater sequencing read data availability (India + global) and leakage-free evaluation metadata

**All API queries in this document were run 2026-12-24 / 2026-12-25 (IST).** Numbers are as of that date. ENA's `filereport` endpoint and NCBI E-utilities were queried directly from the command line; where a number comes from a paper rather than an API it is labelled as such. Anything I could not confirm is marked **UNVERIFIED**.

Two reusable query templates used throughout:

- ENA run-level: `https://www.ebi.ac.uk/ena/portal/api/filereport?accession=<ACC>&result=read_run&fields=run_accession,sample_accession,instrument_platform,instrument_model,library_strategy,library_source,library_selection,library_layout,base_count,read_count,fastq_bytes,collection_date,country,location,isolation_source,sample_title,first_public,study_title&format=tsv&limit=0`
- NCBI run/experiment count: `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=<ACC>[BioProject]&retmax=0` → read `<Count>`

---

## 1. The two known Indian BioProjects (PRJNA1110039, PRJNA728440)

### Takeaway
Both are fully public with no access restriction, and PRJNA1110039 is **much larger than previously flagged** — 556 runs over a continuous 12-month window (June 2022 – May 2023) across Maharashtra, ARTIC V5.3.2 amplicons, 41.5 GB of FASTQ. PRJNA728440 is genuinely tiny (6 runs, March 2021) and should be treated as a smoke-test, not an evaluation set.

### Cited Findings

**PRJNA1110039 — "Wastewater surveillance of open drains for SARS-CoV-2 lineages: Maharashtra State (India) during June 2022 to May 2023" (CSIR-NCL / CSIR-NEERI / IISER Pune)**

Query: ENA `filereport?accession=PRJNA1110039&result=read_run&fields=...&format=tsv&limit=0` — [ENA portal API](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1110039&result=read_run&fields=run_accession,instrument_platform,instrument_model,library_strategy,library_source,library_selection,library_layout,base_count,read_count,fastq_bytes,collection_date,country,isolation_source,sample_title,first_public&format=tsv&limit=0)

- **556 runs, 556 distinct BioSamples** (1 run per sample) — ENA portal API, fields `run_accession`, `sample_accession`
- **Platform mix: 497 Oxford Nanopore MinION + 59 Illumina MiSeq** — fields `instrument_platform`, `instrument_model`
- **Library: 100% `AMPLICON` / `METAGENOMIC` / `RANDOM PCR` / `SINGLE`** for all 556 runs — fields `library_strategy`, `library_source`, `library_selection`, `library_layout`
- **Collection dates: 2022-06-06 to 2023-05-23, all 556 runs dated** (no missing dates). Monthly counts: 2022-06 n=13, 2022-07 n=43, 2022-08 n=63, 2022-09 n=30, 2022-10 n=6, 2022-11 n=9, 2022-12 n=87, 2023-01 n=17, 2023-02 n=63, 2023-03 n=94, 2023-04 n=86, 2023-05 n=45 — field `collection_date`
- **Geography: `country` = "India: Maharashtra" for all 556 runs.** `location` field is empty. Site identity is encoded only in `sample_title` (e.g. SMK71B, BY71, KOP52B, PMC52B, BUD51, STR64A) — ENA portal API
- **`isolation_source`: 497 = "environmental", 59 = "STP"** (the 59 "STP" rows are exactly the Illumina MiSeq rows) — ENA portal API
- **Size: 4.720 × 10^10 total bases; median run 7.18 × 10^7 bases (min 4.34 × 10^6, max 6.35 × 10^8); 41.48 GB total `fastq_bytes`, median 59.1 MB per run** — fields `base_count`, `fastq_bytes`
- **Public since: 492 runs 2024-05-22, 59 runs 2024-05-12, 5 runs 2024-05-26.** All served by ENA's open filereport endpoint with no authentication — field `first_public`
- **Primer scheme: "Artic V5.3.2 NCOV-2019 panel" (Integrated DNA Technologies)**, cDNA from SuperScript IV VILO, ONT "PCR tiling – classic" protocol SQK-LSK109 + EXP-NBD196 on a MinION Mk1C; some samples outsourced to **Illumina NextSeq 550** with Illumina COVIDSeq RUO kits; reads aligned to MN908947.3 — [Matra et al., Heliyon 2025, 10.1016/j.heliyon.2025.e42534, Methods](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11876887/fullTextXML)
- **Paper's data-availability statement, verbatim:** "Sequencing data of wastewater samples have been submitted to NCBI under BioProject ID PRJNA1110039 and the BioSample database ( S Table- 5 )." — [same source](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11876887/fullTextXML)
- **Scope per the paper title: 23 cities of Maharashtra** — [Heliyon full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11876887/fullTextXML)
- **CONFLICT:** the paper names **NextSeq 550** as the Illumina platform; ENA/SRA metadata records the 59 Illumina runs as **Illumina MiSeq**. Prefer the archive field for pipeline decisions but note the discrepancy.
- **Primer scheme is NOT in the SRA metadata.** `efetch db=sra&id=SRR28985991` returns `<DESIGN_DESCRIPTION>NA</DESIGN_DESCRIPTION>` and no `LIBRARY_CONSTRUCTION_PROTOCOL` — [NCBI efetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR28985991). The ARTIC V5.3.2 assignment comes only from the paper.

**PRJNA728440 — "2019-nCoV (SARS-CoV-2) Wastewater Surveillance in Pune city" (CSIR-NCL)**

Query: same ENA template with `accession=PRJNA728440`

- **6 runs, 6 BioSamples** — ENA portal API
- **Platform: 6/6 Oxford Nanopore MinION.** Library: 6/6 `WGS` / `VIRAL RNA` / `PCR` / `SINGLE` — note this is registered as **WGS, not AMPLICON**, unlike PRJNA1110039
- **Collection dates: only 5 of 6 runs have a date; range 2021-03-10 to 2021-03-30. One run (SRR14475078) has `collection_date` = "NA"** — field `collection_date`
- **Geography strings are free-text and inconsistent: "India:Pune_Near_Deccan" (n=3), "India:Pune_Deccan" (n=2), "India:Pune_Deccan_&_Near_Deccan" (n=1)** — field `country`
- **Size: 3.320 × 10^9 total bases, median run 6.84 × 10^8 bases; 3.45 GB total FASTQ, median 713.7 MB/run** — these are much deeper per-run than PRJNA1110039
- **Public since 2021-06-15, all 6 runs** — field `first_public`
- Sample titles: Wastewater08–Wastewater12, Wastewater-P
- **Primer scheme: UNVERIFIED.** Not present in ENA fields; I did not locate the matching paper's methods section.

### Inferences
- PRJNA1110039 alone gives ~556 labelled site-weeks across a continuous year. That is enough for a time-blocked (train-on-past / test-on-future) retrospective evaluation, which is the leakage-free design the project needs — and the December 2022 and March–April 2023 peaks (87, 94, 86 runs) coincide with the XBB.* and recombinant-rich period, exactly when an abstention layer should fire.
- The platform split inside PRJNA1110039 (497 ONT vs 59 Illumina, with the Illumina subset also being the only `STP` rows rather than `environmental`) is a free, built-in covariate shift. It is an ideal held-out axis for testing whether the abstention layer generalises across platform, without needing any extra data.
- The missing `location` field and the opaque `sample_title` codes mean **site-level grouping must be reconstructed by hand** from the paper's supplementary S Table 5. Without that, the student cannot do site-held-out cross-validation and is limited to time-held-out splits.
- PRJNA728440 is too small for any statistical claim (n=6, one month, one city). Use it only as a nanopore-ingest smoke test.

### Gaps
- Exact per-site mapping of the 556 `sample_title` codes to the 23 Maharashtra cities. It is in Heliyon S Table 5 (an Excel supplement), which I did not download.
- Primer scheme and amplicon version for PRJNA728440.
- Whether the 59 Illumina runs in PRJNA1110039 used ARTIC V5.3.2 or the Illumina COVIDSeq primer set (the paper implies COVIDSeq for the Illumina subset, but does not state it unambiguously).

---

## 2. Other Indian wastewater sequencing data

### Takeaway
The earlier round badly undercounted. There are **at least ~3,700 public Indian wastewater SARS-CoV-2 sequencing runs** across nine BioProjects spanning Nov 2021 – Apr 2024 and at least 30 sites in Pune, Mumbai, Delhi, Chennai, Kolkata, Nagpur and 23 Maharashtra cities. The Bengaluru 28-STP study's accession **has been found: PRJNA916712**.

### Cited Findings

Discovery query (NCBI BioProject, 90 hits, then filtered on India-related strings in title/organisation): `esearch.fcgi?db=bioproject&term=(wastewater[Title] OR sewage[Title] OR wastewater[Abstract] OR sewage[Abstract]) AND (India[Title] OR India[Abstract] OR Pune[All Fields] OR Bengaluru[All Fields] OR Bangalore[All Fields] OR Hyderabad[All Fields] OR Chennai[All Fields] OR Ahmedabad[All Fields])&retmax=100` followed by `esummary.fcgi?db=bioproject` — [NCBI E-utilities](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=bioproject&term=wastewater+India)

Cross-check: `esearch.fcgi?db=sra&term=("Severe acute respiratory syndrome coronavirus 2"[Organism]) AND (wastewater[All Fields] OR sewage[All Fields]) AND India[All Fields]&retmax=0` → **`<Count>335</Count>`**. Note this SRA-level text query *badly undercounts* relative to the per-BioProject counts below, because most Indian wastewater runs are registered under organism `wastewater metagenome`, not under the SARS-CoV-2 taxon. **Do not use the 335 figure.**

**Indian wastewater SARS-CoV-2 read sets, verified run-by-run via the ENA template:**

| BioProject | Title / submitter | Runs | Platform | Library | Collection dates | Volume |
|---|---|---|---|---|---|---|
| **PRJNA931732** | "Wastewater Surveillance of SARS-CoV-2 in Pune' India" — CSIR-NCL | **1,068** | NextSeq 550 n=442, Illumina MiSeq n=540, MinION n=86 | AMPLICON/VIRAL RNA n=442; AMPLICON/METAGENOMIC n=626 | 2021-11-01 → 2023-05-30 | 146.7 Gbases |
| **PRJNA1260696** | "Wastewater Raw sequence reads for SARS-CoV-2" — CSIR-CCMB | **946** | Illumina (all) | AMPLICON (all) | 2021-12-16 → 2024-04-06 | 0.485 Tbases |
| **PRJNA1110039** | Open drains, Maharashtra — CSIR-NCL | **556** | MinION n=497, MiSeq n=59 | AMPLICON/METAGENOMIC | 2022-06-06 → 2023-05-23 | 47.2 Gbases / 41.5 GB |
| **PRJNA1116703** | "Wastewater Surveillance of SARS-CoV-2 in Pune, India (December' 2023 to April'2024)" — CSIR-NCL | **534** | MinION (all) | AMPLICON/METAGENOMIC | 2023-12-01 → 2024-04-15 | 31.0 Gbases |
| **PRJNA916712** | "SARS-CoV-2 infection dynamics and genomic surveillance to detect variants in wastewater — a longitudinal study" — **Tata Institute for Genetics and Society (Bengaluru)** | **303** | Illumina HiSeq 2500 (all) | AMPLICON/VIRAL RNA | 2022-01-03 → 2022-06-27 | 21.4 Gbases |
| **PRJNA1308101** | "Respiratory virus infection dynamics and genomic surveillance to detect seasonal influenza subtypes in wastewater" — TIGS | **212** | NovaSeq 6000 (all) | **RNA-Seq**/VIRAL RNA | 2021-08-02 → 2023-06-27 | `base_count` empty in ENA |
| **PRJNA896334** | "2019-nCoV (SARS-CoV-2) Wastewater Surveillance in on-campus STP: INDIA" — CSIR-NCL | **191** | MinION n=97, NextSeq 500 n=56, NextSeq 550 n=38 | AMPLICON/VIRAL RNA | 2021-11-08 → 2024-04-25 | 23.0 Gbases |
| **PRJNA842541** | "RNA-Seq of Untreated Sewage to Assess COVID-19 and Endemic Viruses in India" — University of Nottingham | **140** | HiSeq 2500 (all) | **RNA-Seq**/METATRANSCRIPTOMIC | 2021-02-03 → 2021-04-03 | **771.8 Gbases** (deep metatranscriptomes) |
| **PRJNA1474402** | "INSACOG SARS-CoV-2 Wastewater Surveillance in Nagpur, India" — CIIMS-Advanced Research Center | **71** | Illumina MiSeq (all) | AMPLICON/METAGENOMIC | 2023-03-13 → 2024-02-26 | 18.1 Gbases; **first_public 2026-06-14** |
| PRJNA1077460 | SARS-CoV-2 from clinical stool and sewage, central India — Gandhi Medical College | 22 | NovaSeq X | WGS/VIRAL RNA | 2022-08-08 → 2024-03-27 | 23.4 Gbases |
| PRJNA1065621 | "Metagenomic analysis of open drain wastewater samples" — Alliance for Pathogen Surveillance Innovations, India | 17 | NovaSeq 6000 | WGS/METAGENOMIC | 2022-01 (month-precision only) | 87.2 Gbases |
| PRJNA931109 | "Sewage Surveillance of SARS CoV-2" — JNTUH (Hyderabad) | 14 (SRA esearch) | UNVERIFIED | UNVERIFIED | UNVERIFIED | UNVERIFIED |
| PRJNA736211 | "Genomic surveillance of SARS-CoV-2 in wastewater in Gujarat, India" — Gujarat Biotechnology Research Centre | **4** | Ion Torrent S5 | AMPLICON/METAGENOMIC | 2020-10-22 → 2021-02-08 | 0.7 Gbases |
| PRJNA728440 | Pune city — CSIR-NCL | 6 | MinION | WGS/VIRAL RNA | 2021-03-10 → 2021-03-30 | 3.3 Gbases |

— all rows except PRJNA931109 verified via [ENA filereport](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA931732&result=read_run&fields=run_accession,instrument_model,library_strategy,collection_date,country&format=tsv&limit=0); PRJNA931109 via `esearch db=sra&term=PRJNA931109[BioProject]`

- **PRJNA1260696 (CSIR-CCMB) site structure, which is the best-annotated Indian set found: 18 named sites in 4 cities** — Mumbai n=307 (8 sites: Pratiksha Nagar Wadala 45, LBS Marg Bhandup W 45, K J Somaiya Ghatkopar 45, Vakola 44, Mogra Nallah Andheri W 43, Nehru Nagar Kurla E 43, Worli 42), Chennai n=295 (5 sites: Alandur, Nesapakkam, Perungudi, Kodungaiyur, Koyambedu — 59 each), Delhi n=236 (5 sites: Yamuna Vihar 60, Coronation Pillar 60, Shahadra Drain 59, Najafgarh Drain 57), Kolkata n=108 (Anandapur 54, Kestopur 54). Per-year: 2021 n=18, 2022 n=577, 2023 n=329, 2024 n=22 — derived from the `country` and `collection_date` fields of the ENA filereport TSV for PRJNA1260696
- **The Bengaluru 28-STP study is PRJNA916712.** The study title in SRA ("SARS-CoV-2 infection dynamics and genomic surveillance to detect variants in wastewater a longitudinal study") and the submitter (Tata Institute for Genetics and Society) match the published Bengaluru paper: *SARS-CoV-2 infection dynamics and genomic surveillance to detect variants in wastewater – a longitudinal study in Bengaluru, India*, Lancet Reg Health Southeast Asia 11:100151 (April 2023), preprint [medRxiv 2022.07.14.22277616](https://www.medrxiv.org/content/10.1101/2022.07.14.22277616v1.full). The paper reports inlets of **28 STPs covering >11 million people, August 2021 – June 2022**; the SRA collection dates (2022-01-03 → 2022-06-27) cover only the later part of that window, so **the Aug–Dec 2021 portion appears not to be in this BioProject.**
- A companion Bengaluru paper, *Localized wastewater surveillance showed correlation but no early warning during Bengaluru's Omicron wave*, PLOS Glob Public Health 2026 (PMID 41961879, PMC13068238), covers the same 28 plants — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22Localized%20wastewater%20surveillance%22&format=json)
- A related TIGS paper exists for the influenza/RSV project: *Respiratory virus infection dynamics and genomic surveillance to detect seasonal influenza subtypes in wastewater*, PLOS Glob Public Health 2025 (PMID 40938866, PMC12431432) — Europe PMC search, same endpoint
- **Indian wastewater papers located but whose accessions I could not pin to a specific BioProject:** *Early detection of KP.2 SARS-CoV-2 variant using wastewater-based genomic surveillance in Pune, Maharashtra, India* (J Travel Med, PMID 39018237); *Wastewater surveillance of SARS-CoV-2 in open drains of two Indian megacities* (Environ Sci Pollut Res, PMID 39078552); *Wastewater-based genomic surveillance of SARS-CoV-2 in vulnerable communities in Mumbai* (Indian J Med Res 2024, PMC11801778); *Wastewater surveillance in post-omicron silent phase uncovers silent waves and cryptic transmission* (Sci Total Environ, PMID 39396788) — all from the Europe PMC query `(wastewater AND Pune AND "SARS-CoV-2") AND (SRC:MED OR SRC:PPR)`, hitCount **71** — [Europe PMC REST](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%28wastewater%20AND%20Pune%20AND%20%22SARS-CoV-2%22%29&format=json&pageSize=25)
- **Two Indian projects are registered at NCBI but return no rows at ENA:** PRJNA1573673 (St. Xavier's College Kolkata, "Wastewater Raw sequence reads") and PRJNA1499927 (ONEOMICS, shotgun metagenomic profiling with SARS-CoV-2). ENA filereport returned zero rows for both — the student must check these in the SRA Run Selector directly.
- Also registered: **PRJDB15925 "Kolkata sewage project"** (Okayama University collaborative research centre) — found in the BioProject esummary output; run count and content **UNVERIFIED**.

### Inferences
- The "not enough Indian data" risk is resolved. Summing the verified SARS-CoV-2-targeted amplicon sets (PRJNA931732 1,068 + PRJNA1260696 946 + PRJNA1110039 556 + PRJNA1116703 534 + PRJNA916712 303 + PRJNA896334 191 + PRJNA1474402 71 + PRJNA728440 6) gives **3,675 Indian wastewater runs**, covering **Nov 2021 – Apr 2024 continuously**, four metros plus 23 Maharashtra cities, and all three major platforms. This is comfortably enough for a statistically meaningful retrospective evaluation with time-blocked and city-held-out splits.
- **Recommended download order:** (1) PRJNA1110039 — smallest per-run, cleanest dates, has a matched paper with the primer scheme, 41.5 GB total; (2) PRJNA1260696 — the only set with real site names, so the only one that supports true site-held-out cross-validation; (3) PRJNA1116703 — a clean, platform-homogeneous (all MinION) 2023-12→2024-04 block that sits *after* most of the others, which makes it a natural final temporal holdout; (4) PRJNA931732 — largest and most heterogeneous, good for the platform-shift arm but 146.7 Gbases; (5) PRJNA916712 — the only HiSeq 2500 set, a third platform axis.
- PRJNA1474402 (Nagpur) became public only 2026-06-14, so no published method is likely to have used it. That makes it the single best candidate for a genuinely unseen evaluation block — nothing in any pre-2026 pipeline could have been tuned on it.
- PRJNA1308101 and PRJNA842541 are RNA-Seq/metatranscriptomic, not amplicon. They are the right data for testing abstention under a *protocol* shift (uneven, non-tiled coverage breaks most deconvolution assumptions), and PRJNA842541's 771.8 Gbases over only 140 runs means very deep per-sample data.
- PRJNA896334's date range (2021-11 → 2024-04) overlaps PRJNA931732, PRJNA1116703 and PRJNA1110039. **Samples may be re-sequenced or re-deposited across CSIR-NCL projects.** The student must de-duplicate on BioSample accession *and* on (site, date) before splitting, or temporal leakage will enter through the back door.

### Gaps
- PRJNA931109 (JNTUH Hyderabad, 14 runs) — no ENA detail retrieved.
- PRJDB15925, PRJNA1573673, PRJNA1499927 — content unverified.
- The "Pune 442-sample STP study" could not be matched to a specific publication or accession. PRJNA931732 (1,068 runs, Pune, Nov 2021 – May 2023) is the most likely home for it, but **I could not confirm a 442-sample count in any paper**, and 1,068 runs ≠ 442 samples. The student should check whether PRJNA931732's 1,068 runs collapse to ~442 BioSamples; I did not count distinct BioSamples for that project.
- No Ahmedabad, Jaipur or Lucknow SARS-CoV-2 wastewater read set was found. The Gujarat set (PRJNA736211) is 4 runs only.

---

## 3. Global wastewater read archives

### Takeaway
Raw reads are public for essentially every major national and state programme — there are **64,710 SARS-CoV-2 wastewater runs in SRA globally** and 154 dedicated BioProjects. The single largest verified set is **CDC/Biobot PRJNA839090 at 22,969 runs / 48.1 Tbases**. There is also a purpose-built **gold-standard ground-truth dataset (PRJNA1031245)** of synthetic mixtures of known composition.

> **METHODOLOGICAL WARNING — read before using any count in the table below.** `esearch db=sra&term=<ACC>[BioProject]` and ENA `filereport?result=read_run` **disagree, sometimes by 8×**. Where I obtained both, ENA's run-level count is the one to trust, because it enumerates actual retrievable runs. Verified disagreements: NY State PRJNA896605 **26,535 (NCBI) vs 3,202 (ENA)**; Dutch RIVM PRJEB88516 **18,114 vs 3,751**; Switzerland PRJEB44932 **8,621 vs 3,183**; Austria PRJEB48985 **8,570 vs 5,814**. In the reverse direction, GenomeTrakr PRJNA757291 returned **0 (NCBI) but 3,015 runs (ENA)**. The student must confirm every accession with a `filereport` call and should not plan storage or compute off the NCBI counts.

### Cited Findings

- **Global scale:** `esearch.fcgi?db=sra&term=("Severe acute respiratory syndrome coronavirus 2"[Organism]) AND (wastewater[All Fields] OR sewage[All Fields])&retmax=0` → **`<Count>64710</Count>`** — [NCBI E-utilities](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=wastewater+sars-cov-2)
- **154 dedicated BioProjects:** `esearch.fcgi?db=bioproject&term=(wastewater[Title] OR sewage[Title]) AND (SARS-CoV-2[Title] OR SARS-CoV-2[Organism] OR COVID[Title] OR "severe acute respiratory syndrome coronavirus 2"[Organism])&retmax=300` → **`<Count>154</Count>`** — same endpoint, `db=bioproject`

**Counts from `esearch db=sra&term=<ACC>[BioProject]` (SRA record counts, run 2026-12-24):**

| Accession | Programme / submitter | SRA count | Notes |
|---|---|---|---|
| PRJNA896605 | New York State wastewater surveillance (NY DoH / Syracuse Univ.) | **26,535** | **contradicted — ENA returns 3,202 runs; do not use 26,535** |
| PRJEB55313 | "Wastewater monitoring of COVID in UK" — University of Liverpool | **23,536** | |
| PRJNA839090 | "Wastewater monitoring for SARS-CoV-2 across the United States (**CDC/NWSS**/Biobot Analytics)" | **22,969** | CDC NWSS reads ARE public |
| PRJNA850375 | SARS-CoV-2 Colorado wastewater genomic surveillance (CDPHE) | **19,909** | |
| PRJEB88516 | "Tiled-amplicon sequencing of SARS-CoV-2 from Dutch wastewater samples" — **RIVM** | **18,114** | |
| PRJNA957477 | SARS-CoV-2 wastewater surveillance (Verily Life Sciences) | **16,186** | |
| PRJEB44932 | "Surveillance of SARS-CoV-2 genomic variants in wastewater in Switzerland" — SIB / **ETH Zurich CBG (V-pipe group)** | **8,621** (NCBI) vs **3,183** (ENA) | see conflict below |
| PRJEB48985 | "Wastewater SARS-CoV-2 Sequencing" — Institute of Hygiene and Applied Immunology (**Austria, VaQuERo**) | **8,570** | |
| PRJEB72806 | SARS-CoV-2 wastewater surveillance, **Denmark** 2021-2023 — Statens Serum Institut | **5,348** | |
| PRJNA1358278 | Wastewater genomic sequencing of SARS-CoV-2 from **Quebec, Canada** — McGill | **3,197** | |
| PRJNA746354 | Wastewater monitoring across the US (HHS Protect/NWSS/Biobot) | **3,188** | |
| PRJNA907019 | "**CDC NWSS** - SARS-CoV-2 Wastewater Sequencing" — Washington State DoH / GenomeTrakr | **3,113** | |
| PRJNA886720 | North Carolina wastewater — UNC Charlotte Environmental Monitoring Lab | **1,809** | |
| PRJNA729801 | **Rothman et al.**, Southern California metatranscriptomics | **640** | ENA: 640 runs |
| PRJNA1127571 | SARS-CoV-2 Wastewater Sequencing — University of British Columbia (**Canada**) | **496** | |
| PRJNA934936 | Massachusetts State Public Health Laboratory | **334** | |
| PRJNA1031245 | "**A gold standard dataset for lineage abundance estimation from wastewater**" — UNC Charlotte | **252** | ENA: 252 runs |
| PRJEB76651 | SARS-CoV-2 Wastewater Surveillance in **Norway** 2022-2023 — NIPH | **228** | |
| PRJNA1498729 | US **NWSS**: Chicago Wastewater Surveillance — Regional Innovative Public Health Laboratory | **130** | |
| PRJNA736964 | "A pan-European study of SARS-CoV-2 variants in wastewater under the **EU Sewage Sentinel System**" — TU Darmstadt | **54** | |
| PRJNA977723 | SARS-CoV-2 wastewater genome sequencing for **SASEA (San Diego)** | **49** | small; not the main Freyja-paper corpus |
| PRJNA757291 | "**GenomeTrakr umbrella** for SARS-CoV-2 wastewater data" — FDA CFSAN | **0** | **contradicted — ENA returns 3,015 runs; the NCBI 0 is wrong** |
| PRJNA1476757 | SARS-CoV-2 **California** wastewater genomic surveillance — CDPH | **0** | 0 at both NCBI and ENA; registered, no reads retrievable |
| PRJEB87405 | "SARS-CoV-2: wastewater surveillance" — EBI | **0** | 0 at both NCBI and ENA; umbrella |

— all from [NCBI E-utilities esearch, db=sra](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi)

**Run-level detail verified at ENA (query: the standard `filereport` template with `fields=run_accession,instrument_platform,library_strategy,base_count,collection_date,country,study_title&limit=0`). These supersede the NCBI counts in the table above wherever the two differ:**

| Accession | Programme | ENA runs | Platform | Library strategy | Collection dates | Volume |
|---|---|---|---|---|---|---|
| **PRJNA839090** | CDC/NWSS/Biobot, USA | **22,969** | Illumina (all) | **WGS** (all) — not amplicon | 2022-02-27 → some runs **"missing"** | **48.096 Tbases** |
| **PRJEB48985** | Austria (VaQuERo) | **5,814** | Illumina (all) | AMPLICON (all) | 2020-07-29 → 2022-02-08 | 7.454 Tbases |
| **PRJEB88516** | Netherlands RIVM | **3,751** | Illumina (all) | AMPLICON (all) | 2021-03-29 → **2025-12-15** | 0.495 Tbases |
| **PRJNA896605** | New York State | **3,202** | **Ion Torrent (all)** | AMPLICON (all) | 2022-09-12 → 2025-07-06 | 0.034 Tbases |
| **PRJEB44932** | Switzerland (ETH/V-pipe) | **3,183** | Illumina 3,163; ONT 14; **ELEMENT 6** | **WGA 2,857**; RNA-Seq 326 | 2020-08-02 → 2024-09-02 | 8.569 Tbases |
| **PRJNA907019** | CDC NWSS, Washington State | **3,113** | Illumina (all) | AMPLICON (all) | **"2014-08-01"** → **"not provided"** | 0.728 Tbases |
| **PRJNA757291** | **GenomeTrakr umbrella (FDA CFSAN)** | **3,015** | Illumina 2,689; ONT 264; **PacBio SMRT 62** | AMPLICON 2,408; WGS 607 | 2020-12-28 → 2025-02-13 | 1.657 Tbases |
| **PRJNA729801** | Rothman, S. California | **640** | Illumina (all) | Targeted-Capture 268; RNA-Seq 277; AMPLICON 95 | 2020-04-21 → 2021-08-18 | 1.700 Tbases |
| **PRJNA1031245** | Gold standard dataset, NC | **252** | ONT (all) | AMPLICON (all) | 2023-04-10 → 2023-04-27 | 0.160 Tbases |
| **PRJNA977723** | San Diego SASEA | **49** | Illumina (all) | AMPLICON (all) | 2020-12-02 → 2021-06-23 | 0.003 Tbases |
| PRJNA1476757 | CDPH California | **0 rows at ENA** | — | — | — | — |
| PRJEB87405 | EBI "SARS-CoV-2: wastewater surveillance" | **0 rows at ENA** | — | — | — | — |

Additional geography/quality notes from the same TSVs:
- **PRJEB48985 (Austria) has 3,126 of 5,814 runs with a blank `country` field**, plus Austria 2,663, Liechtenstein 24, and one null. Over half the project is geographically unlabelled in the archive.
- **PRJNA896605 (NY) has 54 blank-country runs** and one labelled only "USA"; 3,147 are "USA: New York".
- **PRJNA907019 (CDC NWSS WA) has corrupt collection dates** — the minimum is "2014-08-01" (six years before the pandemic) and the maximum sorts as the literal string "not provided". 195 of 3,113 runs have a blank `country`.
- **PRJNA839090 (CDC/Biobot) is genuinely multi-state**: Pennsylvania 483, Washington 871, Illinois 247, Connecticut 755 among others; some runs have `collection_date` = "missing".
- **PRJNA757291 (GenomeTrakr) is also multi-state**: Alabama 164, Mississippi 166, Nevada 433, Maryland 404 among others.

**Detail for four of these, expanded:**

- **PRJEB44932 (Switzerland / ETH V-pipe): 3,183 runs — Illumina n=3,163, Oxford Nanopore n=14, ELEMENT n=6; library strategy WGA n=2,857 and RNA-Seq n=326; collection dates 2020-08-02 → 2024-09-02; 8.569 Tbases; `country` = "Switzerland" for all 3,183.** The four-year continuous span is the longest single-country series found. — [ENA filereport PRJEB44932](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB44932&result=read_run&fields=run_accession,instrument_platform,library_strategy,base_count,collection_date,country&format=tsv&limit=0)
- **CONFLICT on PRJEB44932:** NCBI `esearch db=sra` reports 8,621 records; ENA `filereport` returns 3,183 runs. The likely cause is child studies under an ENA umbrella, or a difference between SRA experiment records and ENA run records. **The student must reconcile this in the SRA Run Selector before relying on either number.**
- **PRJNA1031245 (gold standard dataset): 252 runs, all Oxford Nanopore, all AMPLICON, collection dates 2023-04-10 → 2023-04-27, 0.160 Tbases, `country` = "USA: North Carolina" for all 252** — [ENA filereport PRJNA1031245](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1031245&result=read_run&fields=run_accession,instrument_platform,library_strategy,base_count,collection_date,country&format=tsv&limit=0)
- The gold-standard dataset is described in *A Gold Standard Dataset for Lineage Abundance Estimation from Wastewater* (Moon et al.), preprint [medRxiv 2024.02.15.24302811](https://www.medrxiv.org/content/10.1101/2024.02.15.24302811.full.pdf), published version PMC11308188 / PMID 38971244. Per search-surfaced description, the dataset was "constructed from synthetic viral control mixtures of known composition, spiked into a wastewater RNA matrix and sequenced on the Oxford Nanopore Technologies platform," and the authors found that **Freyja outperformed the other CDC pipeline tools in correctly identifying lineages present in the control mixtures**.
- **PRJNA729801 (Rothman et al., Southern California): 640 runs, all Illumina; library strategies Targeted-Capture n=268, RNA-Seq n=277, AMPLICON n=95; collection dates 2020-04-21 → 2021-08-18; 1.700 Tbases; `country` = "USA: California" for all 640** — [ENA filereport PRJNA729801](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA729801&result=read_run&fields=run_accession,instrument_platform,library_strategy,base_count,collection_date,country&format=tsv&limit=0)
- **Other national programmes visible in the BioProject list** (counts not retrieved): Korea KDCA PRJNA1332254; Germany TU Darmstadt PRJNA1283912 and PRJNA789814 (Frankfurt airport); Japan PRJDB19812 and PRJDB42481; South Africa NICD PRJNA941107 and Univ. Venda PRJNA980445; Ethiopia EPHI PRJNA1225690; Rwanda PRJNA1228054; Australia SA Water PRJNA1558275 and WEHI Victoria PRJNA992940; Hong Kong PRJNA1004046; Belgium Sciensano PRJNA1268157; Italy Spallanzani PRJNA1250441; Finland THL PRJNA1042787; Northern Ireland PRJNA1271417; Ginkgo Bioworks aircraft PRJNA907808 — [NCBI BioProject esummary output](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=bioproject)
- **A second, purely in-silico benchmark exists:** 100 simulated wastewater samples built as in-silico mixtures of BA.1, BA.2, Delta, Delta–Omicron recombinants **and a synthetic 'novel' lineage** — [PMC11165662](https://pmc.ncbi.nlm.nih.gov/articles/PMC11165662). The explicit inclusion of a synthetic novel lineage makes this directly relevant to an OOD/abstention layer.

### Inferences
- Raw reads, not just processed outputs, are public for CDC NWSS (PRJNA839090, PRJNA746354, PRJNA907019, PRJNA1498729), the Netherlands RIVM (PRJEB88516), Switzerland (PRJEB44932), Austria (PRJEB48985), Denmark (PRJEB72806), Norway (PRJEB76651) and Canada (PRJNA1358278, PRJNA1127571). The question "is raw read data public?" is answered yes for every one of these.
- **PRJNA1031245 is the highest-value single download in this entire report.** It is the only dataset found with *known* ground-truth lineage proportions in a real wastewater matrix, which means it can calibrate the abstention threshold against true error rather than against a proxy. 252 ONT runs is also small enough to process on a student's hardware.
- A credible three-tier evaluation is now available without any synthetic data generation of the student's own: (a) PRJNA1031245 + the PMC11165662 in-silico set as known-truth calibration; (b) Indian projects as the primary real-read arm; (c) Switzerland PRJEB44932 (4-year span, 3 platforms) or the Dutch RIVM set as an out-of-country generalisation arm.
- PRJEB87405 and PRJNA1476757 return zero rows at **both** archives, which is a reminder that **a BioProject accession in a paper does not guarantee retrievable reads.** Always confirm with a `filereport` call before planning around an accession.
- **PRJNA757291 (GenomeTrakr) turned out to be one of the more useful global sets, not an empty umbrella**: 3,015 runs over 2020-12 → 2025-02 across many US states, and it is the only wastewater project found containing **PacBio SMRT reads (62 runs)** alongside Illumina and ONT. For an abstention layer that must survive platform shift, a three-platform set inside a single submitting programme is a cleaner experiment than comparing across projects, because protocol and bioinformatics are held closer to constant.
- **Library strategy is not uniform across the global sets and this matters.** PRJNA839090 (the largest, 22,969 runs) is registered as **WGS**, PRJEB44932 as **WGA**, PRJNA729801 mixes Targeted-Capture / RNA-Seq / AMPLICON. Deconvolution tools assume tiled amplicon coverage; feeding them WGS/WGA/capture data is itself an out-of-distribution condition. The student can get a protocol-shift arm for free, but must not silently pool these with amplicon data.
- **PRJEB88516 (Dutch RIVM) extends to 2025-12-15**, the most recent collection date found anywhere. It is the only set that covers lineages designated after most published pipelines were frozen, which makes it the strongest candidate for a true "novel lineage" test.
- **Several sets have unusable or corrupt dates** (PRJNA907019's "2014-08-01" and "not provided"; PRJNA839090's "missing"; PRJEB48985's 3,126 blank countries). Any time-blocked split must drop or repair these rows first — a bogus 2014 date silently assigned to a training fold would leak a 2023 sample into the past.

### Gaps
- **Licence and terms for each dataset were not individually verified.** INSDC (SRA/ENA/DDBJ) data are conventionally free and unrestricted for reuse, but I did not fetch and quote the ENA/SRA terms-of-use text, so treat this as **UNVERIFIED** and have the student read https://www.ebi.ac.uk/ena/browser/about/policies (confirmed HTTP 200) and the NCBI SRA data-use policy directly.
- **UK Environment Agency / national Wastewater Monitoring Programme:** I found UK academic sets (Liverpool PRJEB55313, PRJEB53325, PRJEB53222; Exeter PRJEB62830, PRJEB57192; NIBSC PRJNA649582, PRJNA666219, PRJNA712959; CEFAS PRJNA1177646) but **did not verify an Environment Agency / EMHP submission to INSDC**. Whether the EA programme deposited reads at all is unresolved.
- Run-level detail is still missing for **UK Liverpool PRJEB55313 (23,536 NCBI), Colorado PRJNA850375 (19,909), Verily PRJNA957477 (16,186), Denmark PRJEB72806 (5,348), Quebec PRJNA1358278 (3,197), HHS Protect/Biobot PRJNA746354 (3,188)**. Given that four of the five NCBI counts I did check were inflated 2–8×, **assume these six figures are upper bounds, not run counts**, until confirmed with `filereport`.
- The cause of the NCBI-vs-ENA disagreement was not diagnosed. Plausible explanations are SRA experiment records vs ENA run records, or child studies under an umbrella that `filereport` does not recurse into. Until it is diagnosed, neither number is safely interpretable for the unverified projects.
- **Zenodo, Figshare and Hugging Face were not successfully searched.** No curated, analysis-ready wastewater dataset was located on any of the three. The web search for a Zenodo deposit tied to the gold-standard paper returned only the papers, not a DOI. This is an open question, not a confirmed absence.
- The San Diego / Andersen-lab Freyja-paper corpus: PRJNA977723 has only 49 records, which is too small to be the Freyja paper's main dataset. The actual Freyja-paper accession was not identified.

---

## 4. Clinical sequence metadata for the India comparison arm (without GISAID)

### Takeaway
**This is now the project's biggest real risk, and it is the opposite of what was expected.** The UShER public metadata file contains only **3,141 sequences from India out of 8,473,890** — and only 442 from 2022, 181 from 2023 and 5 from 2024. Without GISAID there is almost no Indian clinical sequence baseline for exactly the 2022–2024 window the wastewater data covers.

### Cited Findings

- **`public-latest.metadata.tsv.gz` is live and downloadable with no authentication: HTTP 200, `Content-Length: 139407466` (139.4 MB), `Last-Modified: Wed, 23 Dec 2026 19:38:55 GMT`** — [UCSC hgdownload](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/public-latest.metadata.tsv.gz) (verified by `curl -I`)
- **Tree version string: "8,473,440 genomes from GenBank, COG-UK and CNCB (2026-12-23); sarscov2phylo 13-11-20 tree with newer sequences added by UShER"** — [public-latest.version.txt](https://hgdownload.soe.ucsc.edu/goldenPath/wuhCor1/UShER_SARS-CoV-2/public-latest.version.txt)
- **Columns in the metadata file (11, exactly):** `strain`, `genbank_accession`, `date`, `country`, `host`, `completeness`, `length`, `Nextstrain_clade`, `pangolin_lineage`, `Nextstrain_clade_usher`, `pango_lineage_usher` — read directly from the downloaded gzip header
- **Total rows: 8,473,890. Rows with `country` == "India": 3,141.** 166 distinct country values; the only India-like values are "India" (3,141) and "Indonesia" (94), so there is no alternative spelling hiding more Indian records — counted from the downloaded file
- **Indian sequences by year: 2020 n=1,082; 2021 n=1,431; 2022 n=442; 2023 n=181; 2024 n=5.** Date range 2020-01 to 2024-02 — counted from the `date` column
- **Top Indian lineages in the file:** B.1.617.2 n=934, B.1.36.8 n=233, B.1 n=230, BA.2 n=137, B.1.36 n=126, B.1.1.7 n=114, B.6 n=75, B.1.36.29 n=66, B.1.113 n=60, B.1.1.306 n=57, B.1.617 n=54, B.1.617.1 n=52, B.1.560 n=51, JN.1.1 n=50, B.1.210 n=46 — counted from `pangolin_lineage`
- **For comparison, the same file's top countries:** USA 3,517,874; England 2,396,946; Germany 766,006; Denmark 505,726; Scotland 372,660; Wales 255,244; Switzerland 150,579; France 102,362; China 73,960; Northern_Ireland 69,142 — counted from the downloaded file
- **GenBank nuccore counts:** `esearch db=nuccore&term="Severe acute respiratory syndrome coronavirus 2"[Organism]` → **9,231,695**. Adding India gives **4,911**, and restricting to near-complete genomes (`AND 29000:35000[SLEN]`) gives **3,475** — [NCBI E-utilities](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&term=sars-cov-2+india). **Important caveat: the returned `<QueryTranslation>` was `"Severe acute respiratory syndrome coronavirus 2"[Organism] AND India[All Fields]` — i.e. `[Country]` is not an indexed nuccore field and the query degraded to a free-text match.** Treat 4,911 as an upper bound of unknown precision; the 3,475 figure is consistent with the UShER count of 3,141 once partial genomes are excluded.
- **NCBI Virus (https://www.ncbi.nlm.nih.gov/labs/virus/) cannot be read by automated fetch.** The URL `.../labs/virus/vssi/#/virus?SeqType_s=Nucleotide&VirusLineage_ss=...taxid:2697049&Country_s=India` returns only navigation chrome and a footer; it is a hash-routed JavaScript single-page app, so the sequence count and the download panel never render to a non-JS client. **The student must open it in a real browser.** The URL structure shows that filtering by country (`Country_s=`) and lineage (`VirusLineage_ss=`) is supported via query parameters; a date filter parameter was not confirmed.
- **The NCBI Datasets v2alpha virus API is not a workaround:** `GET https://api.ncbi.nlm.nih.gov/datasets/v2alpha/virus/taxon/SARS-CoV-2/genome/dataset_report?filter.geo_location=India` returns `{"error":"Not Found","code":404,...}` — verified by curl
- **INSACOG clinical read data IS in SRA**, from `esearch db=sra&term=<ACC>[BioProject]`: PRJEB81436 (INSACOG, Indian Biological Data Centre) **684**; PRJNA1128678 (INSACOG) **305**; PRJNA1130090 (INSACOG Phase-II) **220**; PRJNA1135695 (INSACOG shotgun, THSTI) **48**. Total **1,257 clinical runs** — [NCBI E-utilities](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=PRJNA1128678)

### Inferences
- **The India clinical comparison arm as originally conceived will not work without GISAID.** 442 Indian sequences in all of 2022 and 181 in all of 2023 cannot establish "what lineages were actually circulating in this geography at this time" at the city-month resolution the wastewater data has. India's clinical sequencing went overwhelmingly to GISAID, and GISAID's terms forbid the redistribution this project would need.
- Three honest ways out, in order of preference:
  1. **Reframe the India arm as discovery, not validation.** The point becomes "wastewater reveals lineages that the public clinical record for India does not contain" — which the 3,141-vs-3,675 asymmetry makes a *stronger* story, not a weaker one, and which is exactly what an abstention/OOD layer is for.
  2. **Build the clinical baseline from INSACOG raw reads** (1,257 runs across PRJEB81436 + PRJNA1128678 + PRJNA1130090 + PRJNA1135695) by assembling and Pangolin-typing them. This is extra compute but keeps everything inside INSDC and avoids GISAID entirely. Check the collection-date coverage of these first — I did not retrieve it.
  3. **Move the clinical-validation arm to a country with dense public clinical data** (USA 3.5 M, England 2.4 M, Switzerland 150 k in the UShER file) and keep India as the covariate-shift / low-resource arm. Switzerland is especially attractive because PRJEB44932 gives 3,183 matched wastewater runs over 2020-08 → 2024-09 *and* 150,579 public clinical sequences.
- The UShER file is the right tool for the dated-reference-snapshot arm regardless: it carries `date` + `pangolin_lineage` + `pango_lineage_usher` per sequence, so a "what did the world know on date D" reference set can be reconstructed by filtering rows to `date <= D`. At 139 MB gzipped it is a single download.

### Gaps
- Licence/terms for the UShER public metadata file were not retrieved. It is described as built from GenBank, COG-UK and CNCB (all open), but **I did not find an explicit licence statement** — mark UNVERIFIED.
- NCBI Virus's exact Indian sequence count and whether it offers a collection-date range filter in its download panel — must be checked manually in a browser.
- Collection-date spans of the four INSACOG SRA BioProjects. Without these, option (2) above cannot be costed.
- Whether INSACOG raw reads are amplicon (and on which primer scheme), which determines whether they can be assembled reliably.

---

## 5. Pango designation dates for a lead-time metric

### Takeaway
Designation dates are recoverable, and more precisely than expected — **not from `lineage_notes.txt`, which has no date column, but from the repository's git commit history, whose commit messages literally read "Designate XHL (...)" with ISO timestamps.** There are also 224 dated releases. The licence is **CC BY-NC 4.0**, which matters for a student project.

### Cited Findings

- **`lineage_notes.txt` has exactly two columns, `Lineage` and `Description`, and no date field.** Descriptions sometimes reference proposal issue numbers (e.g. A.2.5.1 "Costa Rica lineage, from #33"; A.2.5.3 "Predominantly Ecuador lineage, from #168") but carry no designation date — [raw lineage_notes.txt](https://raw.githubusercontent.com/cov-lineages/pango-designation/master/lineage_notes.txt). File size 413,033 bytes.
- **Commit history on that file is a direct designation log.** The three most recent commits touching `lineage_notes.txt`: `83e47afa` 2026-12-22T17:50:52Z "Clarify the TA.1 branch in the XHF lineage note"; `3a43ebc9` 2026-12-22T17:44:39Z "**Designate XHL (XFG.23.1, TA.1.1, XFG.23.1)**"; `d660e79d` 2026-12-22T17:14:15Z "**Designate XFC.1.2.2, TU.1 and TU.1.1**" — [GitHub API](https://api.github.com/repos/cov-lineages/pango-designation/commits?path=lineage_notes.txt&per_page=3)
- **224 releases total**, paginated at 100/page over 3 pages (100 + 100 + 24). Most recent five: v1.41 2026-09-24T22:24:46Z, v1.40 2026-08-13T19:15:03Z, v1.39 2026-06-09T18:03:45Z, v1.38 2026-03-13T21:52:17Z, v1.37 2026-01-13T17:29:07Z. Oldest: v.1.0.1 2021-02-11T13:57:01Z — [GitHub releases API](https://api.github.com/repos/cov-lineages/pango-designation/releases?per_page=100)
- **Repository created 2020-06-25T13:49:53Z, last pushed 2026-12-22T17:51:22Z, 51 open issues** — [GitHub repo API](https://api.github.com/repos/cov-lineages/pango-designation)
- **2,675 total issues (all states)** in the repo, available as first-proposal dates — [GitHub search API](https://api.github.com/search/issues?q=repo:cov-lineages/pango-designation+type:issue)
- **Licence: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0).** The `LICENSE.md` file contains only the CC BY-NC 4.0 badge and link. GitHub's API reports the licence as `NOASSERTION` / "Other", so the API metadata alone is misleading — read the file — [LICENSE.md raw](https://raw.githubusercontent.com/cov-lineages/pango-designation/master/LICENSE.md)
- **Repository top-level contents** include `lineage_notes.txt` (413 KB), **`lineages.csv` (91,471,813 bytes ≈ 91.5 MB — the sequence-to-lineage designation table)**, `analyze_lineage_notes.py`, `automated-issue-ref.ipynb` (44.7 KB), `autoref/`, `curation_notes/`, `lineage_constellations/`, plus dedup helper scripts — [GitHub contents API](https://api.github.com/repos/cov-lineages/pango-designation/contents/)

### Inferences
- The cleanest way to build a designation-date table is: `git clone` the repo, then `git log --follow --format='%H %cI %s' -- lineage_notes.txt`, parse commit messages matching `/^Designate /` for lineage names, and take the earliest commit date per lineage. The commit messages are conventionalised enough that this should work; as a fallback, `git log -p` on `lineage_notes.txt` gives the exact commit at which each lineage line first appeared, which is the most defensible definition of "designation date".
- The 224 release tags give a coarser but much cheaper alternative: diff `lineage_notes.txt` between consecutive tags and attribute each new lineage to the earlier tag's `published_at`. Resolution is release-to-release (roughly 1–8 weeks in 2026, tighter in 2021–22) rather than per-commit.
- `automated-issue-ref.ipynb` and `autoref/` suggest the maintainers already maintain a lineage→issue cross-reference. If it is complete, joining it to the GitHub issues API's `created_at` gives **first-proposal dates**, which are earlier than designation dates and therefore a tighter upper bound on achievable lead time. That makes a two-sided lead-time metric possible: wastewater detection vs. first proposal, and vs. formal designation.
- **The CC BY-NC licence is a live constraint.** A student research project is fine, but any derived designation-date table cannot be redistributed for commercial use, and that restriction propagates to anything built on it. It should be stated in the project's own licence file.

### Gaps
- **No ready-made table of designation dates was located.** I did not find one in the repo's top-level contents, and I did not search Zenodo/Figshare for a published version. This may exist; absence here is not confirmed absence.
- I did not verify that every designation commit message follows the `Designate <LINEAGE>` convention across the full 2020–2026 history. Early commits may be formatted differently, which would make the `git log -p` first-appearance method the only reliable one.
- The format and completeness of `autoref/` and whether the issue cross-reference covers all lineages.

---

## 6. Governance: can a student analyse already-public Indian wastewater reads?

### Takeaway
I found **no Indian regulatory requirement specific to re-analysing already-public INSDC wastewater sequencing reads**, and the applicable frameworks point toward exemption — ICMR 2017 classes public-domain and anonymous data as "less than minimal risk", and the DPDP Act 2023 covers only *personal* data. **But every source I could reach is secondary commentary or an institutional SOP, not primary statutory text, and the decision is formally the institutional ethics committee's, not mine.** The student should get a written exemption rather than assume one.

### Cited Findings

- **ICMR National Ethical Guidelines 2017** place research on anonymous or non-identified data, and data already in the public domain, in the **"less than minimal risk"** category, where probability of harm is nil or not expected; cited examples include "research on anonymous or non-identified data/samples, data available in the public domain, meta-analysis" — reported via institutional SOPs citing the guidelines, e.g. [MGMCRI SOP 7C](https://mgmcri.ac.in/wp-content/uploads/2020/06/7C.-Exemption-from-Ethics-Review-of-Research-Study-Protocols.pdf) and [KEM SOP 05-C](https://www.kem.edu/wp-content/uploads/2019/04/SOP-05-C-Exemption-from-the-Ethics-Review-for-Research-Projects.pdf). Primary text is at [ethics.ncdirindia.org ICMR_National_Ethical_Guidelines.pdf](https://ethics.ncdirindia.org/asset/pdf/ICMR_National_Ethical_Guidelines.pdf)
- **Exemption is a screening decision, not automatic.** Institutional SOPs describe the Member Secretary screening the proposal and determining whether it qualifies for exemption based on the ICMR 2017 criteria; some low-risk research may still need IEC review because of publisher or funder requirements — [MGMCRI SOP 7C](https://mgmcri.ac.in/wp-content/uploads/2020/06/7C.-Exemption-from-Ethics-Review-of-Research-Study-Protocols.pdf)
- **A February 2024 ICMR addendum** covers ethical requirements for systematic review / meta-analysis proposals separately, noting these use publicly available studies — [ICMR addendum PDF](https://icmr.gov.in/icmrobject/uploads/Guidelines/1724842157_ethical_requirements_for_systematic_review_metaanalysis_proposals_an_addendum.pdf)
- **DPDP Act 2023 applies only to digital *personal* data.** Section 3 applies the Act to digital personal data within India; commentary notes the Act "does not address non-personal data" and that handling of non-personal data is currently unregulated in India — [India Code, Act 22 of 2023](https://www.indiacode.nic.in/bitstream/123456789/22037/2/a2023-22.pdf); commentary at [ELP Law, Contours of Personal Data under the DPDP Act 2023](https://elplaw.in/wp-content/uploads/2026/03/Contours-of-Personal-Data-under-the-DPDP-Act-2023.pdf) and [KPMG India, Decoding the DPDP Act 2023](https://assets.kpmg.com/content/dam/kpmg/in/pdf/2023/08/decoding-the-digital-personal-data-protection-act-2023.pdf)
- **Anonymised data falls outside the Act** because personal data is defined by identifiability: "personal data refers to data about an individual who is identifiable either by such data or in relation to such data. This implies that anonymized data or non-personal data will not be covered" — [KPMG India / ELP commentary as above]
- **Section 3 also carves out** processing for purely personal or domestic purposes, and personal data that is publicly available or made public under law — [India Code Act 22 of 2023](https://www.indiacode.nic.in/bitstream/123456789/22037/2/a2023-22.pdf)
- **Individual human genomic data would be personal data** under the Act — one commentary notes a single genomic sequence can reveal present conditions, future disease risk, ancestry and information about relatives; the Act has no separate sensitive-data category, unlike the 2019 draft — [LiveLaw, Genetic Data Processing Under DPDPA](https://www.livelaw.in/articles/genetic-data-processing-dpdpa-548278); [SCC Online, Genetic Data Protection under DPDPA](https://www.scconline.com/blog/post/2026/01/05/genetic-data-protection-dpdpa-india-compliance-analysis/)
- **The wastewater samples themselves were collected under ICMR-approved protocols** in at least one case: the PRJNA1110039 study states its RT-PCR kit "is approved by the Indian Council of Medical Research (ICMR), India" — [Heliyon full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11876887/fullTextXML)

### Inferences
- Pooled municipal wastewater viral reads are about as far from "digital personal data" as genomic data gets: there is no data principal, no individual is identifiable, and the data is already publicly released by the depositing institution. On the face of the framework, the DPDP Act 2023 does not reach it and the ICMR guidelines place it in the exempt-eligible category.
- The practical step is procedural, not substantive: file a one-page exemption request with the institution's ethics committee stating that the work uses only anonymous, non-identifiable, already-public INSDC data with no human subjects and no new sample collection, and keep the written exemption on file. This costs little and removes the risk of a publisher or examiner demanding it later.
- Because the INSACOG BioProjects (PRJNA1128678 etc.) contain **clinical** sequence reads from identifiable patients' samples, option (2) in section 4 — assembling INSACOG reads to build a clinical baseline — sits in a different and less clear governance category than the wastewater work. If the student takes that route, the exemption request should cover it explicitly rather than being written only for wastewater.

### Gaps
- **I did not read the primary ICMR 2017 text.** Every ICMR claim above comes from institutional SOPs quoting it. The exact exemption wording must be checked at [ethics.ncdirindia.org](https://ethics.ncdirindia.org/asset/pdf/ICMR_National_Ethical_Guidelines.pdf) before being relied on.
- **DBT / RCGM rules on sequence data were not checked at all.** I found nothing on whether the Review Committee on Genetic Manipulation or DBT's biosafety framework imposes any requirement on computational analysis of public pathogen sequence data. This is an unanswered question, not a cleared one.
- **The DPDP Rules 2025** (the subordinate rules under the Act) were not examined; commentary I found explicitly flagged that they should be checked.
- No source was found that addresses environmental / pooled-population pathogen sequence data in India specifically. All reasoning above is by inference from general personal-data definitions.
- Whether any of the depositing institutions (CSIR-NCL, CSIR-CCMB, TIGS, CIIMS) attach data-use conditions beyond INSDC's own terms. I did not check their BioProject descriptions for such statements.

---

## Appendix: priority download order

Derived from the verified numbers above; this is inference, not a cited finding.

1. **PRJNA1031245** (252 ONT runs, 0.16 Tbases) — known ground truth, calibrate the abstention threshold here first.
2. **PRJNA1110039** (556 runs, 41.5 GB) — primary Indian arm; known primer scheme (ARTIC V5.3.2); built-in ONT/Illumina platform split.
3. **PRJNA1260696** (946 runs, 0.485 Tbases) — the only Indian set with real site names; enables site-held-out CV across 18 sites in 4 metros.
4. **PRJNA1474402** (71 runs, public only since 2026-06-14) — cleanest "nothing was tuned on this" holdout.
5. **PRJNA1116703** (534 ONT runs, Dec 2023–Apr 2024) — late temporal holdout, platform-homogeneous.
6. **PRJNA916712** (303 HiSeq 2500 runs, Bengaluru) — third platform axis.
7. **PRJEB44932** (3,183 runs, 2020-08→2024-09, Switzerland) — out-of-country generalisation with 150,579 matched public clinical sequences.
8. **PRJNA931732** (1,068 runs, 146.7 Gbases) — largest Indian set; de-duplicate against 2, 4, 5 on BioSample and on (site, date) before use.
9. **PRJEB88516** (3,751 runs, Dutch RIVM, extends to **2025-12-15**) — only set covering lineages designated after most published pipelines were frozen; the strongest true novel-lineage test.
10. **PRJNA757291** (3,015 runs, GenomeTrakr) — only set with Illumina + ONT + **PacBio** inside one programme; cleanest platform-shift experiment.

Do **not** size any download from the NCBI `[BioProject]` counts — see the methodological warning in section 3. Four of five checked were inflated 2–8×, and one was wrongly zero.

De-duplication warning: CSIR-NCL deposited PRJNA728440, PRJNA896334, PRJNA931732, PRJNA1110039 and PRJNA1116703 with overlapping date ranges. Collapse on `sample_accession` and on (site, collection_date) before any temporal split.
