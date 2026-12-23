# drug-resistance-analysis

Sequence alignment and mutation analysis of the *Plasmodium falciparum* **pfdhfr** gene to identify antimalarial resistance markers.

> **Status:** work in progress. This is a first bioinformatics project, built to learn the workflow end to end (public data, alignment, mutation calling, quality checks, documentation). All results are **exploratory**: the data are a convenience sample from public records and cannot be used to estimate prevalence in any population.

## Objectives

**Primary objectives**

1. Retrieve and verify the *P. falciparum* 3D7 *pfdhfr* reference sequence and use it as the baseline for comparison.
2. Identify and name pyrimethamine-resistance mutations at codons **51, 59, 108 and 164** in publicly available *pfdhfr* sequences by aligning each one to the reference.
3. Describe the haplotype composition (the combination of residues at the four codons) and compare it between world regions, with 95% confidence intervals, as an exploratory analysis.
4. Assess the quality and provenance of the public data (missing country and year, annotation gaps, records from the same study) and state how these limit the conclusions.

**Secondary objectives**

5. Build a reproducible, documented analysis in a public GitHub repository, with every decision, exclusion and limitation recorded.
6. Add a multiple sequence alignment and a phylogenetic tree coloured by haplotype, and (optionally) map the four residues onto a PfDHFR-TS crystal structure.
7. Use the project as the foundation for a later, better-powered analysis with a sharper research question.

**Learning objectives:** practise Python and Biopython, NCBI Entrez, pandas, basic statistics (Wilson confidence intervals), Git/GitHub, and scientific documentation.

## Background

Sulfadoxine-pyrimethamine (SP) is used for malaria chemoprevention, including intermittent preventive treatment in pregnancy. Pyrimethamine targets the parasite enzyme dihydrofolate reductase-thymidylate synthase (DHFR-TS), encoded by *pfdhfr*. Resistance to pyrimethamine is associated mainly with four amino acid changes:

| Position | Wild-type | Resistant |
|----------|-----------|-----------|
| 51       | N (Asn)   | I (Ile)   |
| 59       | C (Cys)   | R (Arg)   |
| 108      | S (Ser)   | N (Asn)   |
| 164      | I (Ile)   | L (Leu)   |

Parasites carrying N51I + C59R + S108N are called triple mutants. Adding I164L gives the quadruple mutant, associated with the highest level of pyrimethamine resistance.

**Haplotype notation:** four letters for positions 51, 59, 108 and 164, in that order. NCSI is wild-type, IRNI is the triple mutant, IRNL is the quadruple mutant. A dash means the position is not covered by the sequence, and X means an unknown residue.

## Research question

Which of the four resistance mutations are present in public *pfdhfr* sequences, how do they combine into haplotypes, and does the haplotype composition differ between regions in the records available?

## Data

| Item | Details |
|------|---------|
| Reference | 3D7 DHFR-TS, NCBI accession **XM_001351443** (coding sequence 1,827 bp, protein 608 aa). Positions 51, 59, 108, 164 verified as N, C, S, I |
| Stage 1 (pipeline test) | 8 isolates, accessions **OQ738867 to OQ738874**, all citing *Susceptibility of Southeast Asian Plasmodium falciparum isolates to P218*, Int J Antimicrob Agents (2023), submitted by BIOTEC, Thailand. No country or date recorded in the entries |
| Stage 2 (expanded) | NCBI nucleotide records for *P. falciparum* matching *dhfr* or dihydrofolate reductase, retrieved with Biopython Entrez, with country taken from each record's own `country` tag |

**How the expanded dataset was built**

- A first search for the first 500 records returned entries with **no country or year in any record**, so it was abandoned for regional analysis.
- A country-targeted search was then run for 19 countries, requesting up to 60 records each. Results: Nigeria, Ghana, Kenya, Uganda, Senegal, Cameroon, Thailand and Myanmar returned records; Tanzania, Mali, Mozambique, Gabon, Cambodia, Vietnam, Laos, Peru and Colombia returned none; Malawi and Brazil returned one each. **482 unique records were downloaded.**
- 60 downloaded records have no country tag and were excluded.
- Search terms match text anywhere in a record, so the country label used in the analysis (the record's `country` tag) can differ from the country searched.
- Records were taken in NCBI's order, not at random, so this is a convenience sample.

**Records and exclusions so far**

- Records with a country tag and an annotated DHFR protein: **353**, of which **340** cover all four positions with no unknown residue ("usable").
- Three records (MZ485745.1, MZ485724.1, MZ485730.1) were skipped because of invalid amino acid characters.
- **Kenya and Ghana records had no protein annotation** (Kenya 60 tagged, Ghana 6, with 0 annotated proteins). They were recovered by six-frame translation of the nucleotide sequence and kept only if the translation matched 3D7 at 80% identity or better over at least 40 residues. This recovered **35 records (30 usable)**: Kenya 26, Ghana 6, Uganda 3. Of Kenya's 60 tagged records, 34 did not pass the filter because they are *dhps* sequences from the same study (their record descriptions name DHPS), which is the correct outcome.
- Recovered haplotypes were IRNI (25), IRNL (2), and single records of FGNI, ICNI and IRNM. FGNI and IRNM contain residues that are not among the four recognised resistance changes. Inspecting their alignments found no misalignment (see Results), and both are excluded from the frequency calculations.

**Region assignment:** Africa (Nigeria, Ghana, Kenya, Uganda, Senegal, Cameroon, Malawi, Mozambique, Gabon, Tanzania, Mali), Asia (Thailand, Cambodia, Myanmar, Vietnam, Laos), South America (Peru, Colombia, Brazil), and "Other" for any other country tag (largely China in the current data).

## Source studies

The three largest sources of the expanded dataset were read to see how their sequences were produced and whether the subset used here resembles each paper's reported results. The subsets are the first 60 records NCBI returned for each country, not random samples.

**Myanmar: Mandalay region (60 records used).** Molecular profiles of multiple antimalarial drug resistance markers in *P. falciparum* and *P. vivax*, Mandalay region, *Microorganisms* 2022. Finger-prick blood was collected in 2015 from patients before treatment, in four townships around Mandalay (low-transmission setting). There were 129 *P. falciparum* isolates; *pfdhfr* was amplified in 95 by nested PCR, cloned and Sanger-sequenced (at least three clones per fragment). The *pfdhfr* GenBank accessions are OM981569 to OM981663.

| Haplotype (codons 51, 59, 108, 164) | Paper (n = 95) | This analysis (n = 60) |
|--------------------------------------|----------------|------------------------|
| IRNL | 47.4% | 40.0% |
| NRNL | 24.2% | 28.3% |
| IRNI | 22.1% | 25.0% |
| NRNI | 5.3% | 6.7% |
| I164L (any haplotype) | 71.6% | 68.3% |

The subset agrees with the paper to within about 7 percentage points for every haplotype, which supports the alignment and calling pipeline. The 60 records used are accessions OM981604 to OM981663, inside the paper's range, so they are 60 of its 95 *pfdhfr* sequences (the highest-numbered 60, not a random draw). The paper reports the collection year (2015), which is missing from the GenBank records.

**Thailand (60 records used).** The GenBank records cite *Disparate patterns of natural selection on the dihydrofolate reductase-thymidylate synthase...*. This is probably the study published as *Contrasting evolutionary trajectories of pyrimethamine resistance in human and zoonotic malaria parasites*, *Malaria Journal* 2026: it analysed 241 *P. falciparum* patients with symptomatic malaria in Thailand, and NCBI has 242 records tagged Thailand. This identification is not confirmed. The paper states that the quadruple mutant IRNL is common and indicates strong directional selection; the abstract page gives no frequencies, sites or dates. In this analysis the first 60 Thai records are 71.7% IRNI and 28.3% IRNL, which looks different from the paper's description. The most likely reason is that only the first 60 of about 242 records were used, but this has not been tested.

**Kenya: Busia County (22 usable records).** *Persistent and circulating Plasmodium falciparum dhfr and dhps mutations in Busia County, Western Kenya*, *Pathogens* 2026, 15, 233. Patients with symptomatic malaria at Matayos Sub-County Hospital were enrolled from November 2024 to January 2025 (66 enrolled, 61 with *dhfr* results). Targeted PCR and bidirectional Sanger sequencing were used; potential minor alleles were excluded and reads with more than 5% unresolved nucleotides were filtered out. Codons 50, 51, 59, 108 and 164 were scored. The paper reports (n = 61): N51I 85.2%, C59R 75.4%, S108N 32.8%, S108T 19.7% (always with N51I and C59R) and I164L 18.0% (only on an S108T background); the classical quadruple mutant (N51I, C59R, S108N, I164L) was not observed. It lists no GenBank accession numbers; its data statement points to a Zenodo record.

**The Kenyan records here do not match the paper.** All 22 usable Kenyan records carry N at codon 108 and none carry T, whereas the paper reports codon 108 mutated in 52.5% of isolates, so about 47.5% should be wild-type S, and reports I164L only with S108T (our two I164L records have N at 108). The Kenyan records also average 3.4 extra amino-acid changes per record, against 0 to 0.13 in the six largest studies. Until this is explained, the Kenyan results are treated as unreliable. Further checks: the 26 Kenyan *dhfr* records contain no ambiguous bases, and the 34 Kenyan records that failed the identity filter are *dhps* sequences from the same study (their record descriptions name DHPS), so they were correctly rejected. At least 24 of the 26 *dhfr* records carry N at codon 108, yet the paper reports S108N in only 20 of 61 isolates, so the records cannot all be among the isolates the paper describes. This assumes the codon 108 calls are right: the alignment around codons 45 to 66 and 159 to 170 was inspected for two records, but not yet around codon 108. Possible causes, none yet tested: the deposited sequences differ from the analysed isolates, the six-frame translation used to recover them introduced errors, or the records are mislabelled.

## Methods

1. Retrieve the 3D7 reference from NCBI, extract the coding sequence (CDS), translate it, and confirm the four reference residues.
2. Retrieve isolate records in GenBank format. Use the annotated protein translation when available; otherwise translate the nucleotide sequence in six frames and keep the best match to 3D7 under the identity filter above.
3. Replace unrecognised amino acid letters with X before alignment.
4. Align each protein to the reference with Biopython `PairwiseAligner` (global mode, BLOSUM62, gap open -10, gap extend -0.5, free end gaps because most records are partial).
5. Map reference positions 51, 59, 108 and 164 onto each sequence, record the residue found, and build the four-letter haplotype.
6. Mark a record "usable" if all four positions are covered and none is X.
7. Calculate the share of records with each haplotype or mutation per region, with 95% Wilson confidence intervals.
8. Group records by source study (title of the first linked publication, or the submission text when there is none) and repeat the regional comparison after capping each study at 10 randomly chosen records (one draw, then 1,000 repeated draws reporting the 2.5th, 50th and 97.5th percentiles of each draw's regional share), to test whether a few large studies drive the pattern.
9. Set aside records whose four residues are not one of the expected wild-type or resistant forms (N/I at 51, C/R at 59, S/N at 108, I/L at 164) and report them separately. This is an exploratory rule and also excludes rare but real variants.
10. Tree: project each record onto 3D7 reference positions 51 to 164 (114 residues) using its pairwise alignment to the reference (reference-guided alignment; insertions relative to 3D7 are ignored). Keep records with at least 95% of columns holding a real residue, collapse identical sequences into one tip, compute the proportion of differing residues over columns where both sequences have a residue, build a neighbour-joining tree with Biopython, and root it on the 3D7 reference.

## Results so far

**Stage 1 (pipeline test, n = 8).** All 8 Southeast Asian isolates carry N51I + C59R + S108N, and 4 of the 8 also carry I164L. This confirmed that the pipeline works; the sample is too small and too narrow to say anything about a population.

**Stage 2, regional comparison (exploratory).** Includes the recovered Kenya, Ghana and Uganda records. 370 records were usable; 2 more (PX929349.1 FGNI and PX929368.1 IRNM, both from Kenya and both recovered from nucleotide) were set aside for unusual residues, leaving 368 records. **Read these figures together with the Source studies section: they use only the first 60 records per country, and the Kenyan records do not match their source paper.**

| Region | n | IRNI, all records (95% CI) | I164L, all records (95% CI) | IRNI, capped at 10 per study (median, range over 1,000 draws) | I164L, capped (median, range) |
|--------|---|----------------------------|-----------------------------|---------------------------------------------------------------|-------------------------------|
| Africa | 194 | 91.2% (86-94) | 2.1% (1-5) | 93.2% (86.4-98.3) | 1.7% (0.0-5.1) |
| Asia | 120 | 48.3% (40-57) | 48.3% (40-57) | 50.0% (30-65) | 50.0% (30-65) |
| Other | 54 | 77.8% (65-87) | 0.0% (0-7) | 80.0% (50-100) | 0.0% (0-0) |

The first interval in each pair is a Wilson 95% confidence interval that treats every record as independent. The capped ranges are the 2.5th to 97.5th percentile of the regional share across 1,000 random draws of at most 10 records per study (titles lowercased to merge near-duplicates, 89 records per draw: Africa 59, Asia 20, Other 10). They show sampling variation among records, not a confidence interval for any population.

**Results by study (usable, expected residues only).**

| Region | Country | Study | n | IRNI | I164L |
|--------|---------|-------|---|------|-------|
| Africa | Nigeria | Molecular epidemiology and evolution of drug-resistant gene | 60 | 93.3% | 0.0% |
| Africa | Uganda | Direct submission, University of California San Francisco (no linked paper) | 45 | 84.4% | 4.4% |
| Africa | Nigeria | Molecular determinants of sulphadoxine-pyrimethamine resistance | 44 | 93.2% | 0.0% |
| Africa | Kenya | Persistent and circulating *P. falciparum* dhfr and dhps mutations | 22 | 86.4% | 9.1% |
| Africa | Nigeria | Epidemiology and molecular characterization of SP resistance (two title spellings merged) | 14 | 100% | 0.0% |
| Africa | Ghana | Putative molecular markers of *P. falciparum* resistance to antimalarial drugs | 6 | 100% | 0.0% |
| Africa | Nigeria | Direct submission (2025), Central Research Laboratory | 2 | 100% | 0.0% |
| Africa | Cameroon | Direct submission (2023), ICMR | 1 | 100% | 0.0% |
| Asia | Myanmar | Molecular profiles of multiple antimalarial drug resistance markers | 60 | 25.0% | 68.3% |
| Asia | Thailand | Disparate patterns of natural selection on DHFR-TS | 60 | 71.7% | 28.3% |
| Other | China | Polymorphism of drug resistance genes dhfr and dhps | 54 | 77.8% | 0.0% |

**What the checks show**

- **Africa is stable.** Nearly all records are the triple mutant and I164L is rare, with or without the cap (capped median 1.7%, range 0.0 to 5.1). The records come from 8 study groups in 5 countries, with Nigeria contributing 4.
- **I164L in the African records appears only in the Uganda study (2 of 45 records) and in two Kenyan records whose reliability is in question** (see Source studies). None of the roughly 120 Nigerian, 6 Ghanaian or 1 Cameroonian records carry it. These counts are too small to say anything about East versus West Africa.
- **The two Asian studies differ strongly.** I164L is 68.3% in the Myanmar study and 28.3% in the Thailand study; the triple mutant is 25.0% and 71.7%. The pooled "Asia" figure of about 48 to 50% is only the mix of these two studies and has no regional meaning. Asia should be reported by study, not as one number.
- **A single capped draw can mislead.** Two separate single draws gave 30% and 50% for Asian I164L; the 1,000-draw range is 30 to 65%.
- **"Other" is one study** (54 records tagged China) and is a single study's result, not a region.
- **The haplotype NRNL (C59R + S108N + I164L, without N51I) was found only in the Myanmar study** (17 of 60 records), and in no Thai, African or "Other" record. It corresponds to a recognised highly resistant triple-mutant combination that does not include N51I.
- **I164L reaches Myanmar's total through two haplotypes:** 24 IRNL plus 17 NRNL records (41 of 60). In the Thailand study it appears only as IRNL (17 of 60).

**Haplotypes in the two Asian studies (usable records):**

| Study country | IRNI | IRNL | NRNI | NRNL | Total |
|---------------|------|------|------|------|-------|
| Myanmar | 15 | 24 | 4 | 17 | 60 |
| Thailand | 43 | 17 | 0 | 0 | 60 |

**Figure: haplotype composition by country** (countries with at least 5 usable records; the regional chart was dropped because pooling hides the differences between studies).

![Haplotypes by country](haplotypes_by_country.png)

In the chart, IRNI (green) dominates every country except Myanmar. The wild-type haplotype NCSI appears in a small share of Nigerian and Chinese records, ICNI (N51I + S108N, without C59R) in a small share of Uganda, Kenya and China records, and the I164L haplotypes (IRNL, NRNL) are prominent only in Myanmar and Thailand, with a small share of IRNL in Uganda and Kenya.

**Neighbour-joining tree of codons 51 to 164.** All 368 usable records plus the 3D7 reference (369 sequences) cover the whole window and collapse to **37 unique sequences**.

![Neighbour-joining tree of codons 51 to 164](pfdhfr_tree.png)

- **Order from the root:** wild-type (NCSI, 3D7) at the root, then the N51I + S108N double mutant (ICNI), then the triple-mutant cluster (IRNI), then the I164L haplotypes (IRNL, NRNL). This matches the stepwise accumulation of resistance mutations described in the literature.
- **One dominant sequence:** a single IRNI sequence (IRNI_003) is shared by 245 records from several countries, including Nigeria and Thailand.
- **I164L cluster:** NRNL_036 (16 Myanmar records) and IRNL_027 (41 records from Myanmar, Thailand and Uganda) sit together. The same 114-residue sequence appearing in three countries is consistent with a shared resistant lineage, but the window is too short to separate shared ancestry from independent origin.
- **IRNL is not a single clade:** one Kenyan IRNL sequence (IRNL_029) sits inside the Kenyan cluster, apart from the Asian IRNL group (single tip, so only suggestive).
- **Kenya contributes about 19 unique sequences of one record each, with long branches**, and the two Ghanaian tips group among them. The extra changes are concentrated in one study: the Kenyan study (22 records) averages 3.4 changes outside the four resistance codons per record, and 86% of its records have at least one (table below). The source paper does not explain it and the records do not match its genotype counts (see Source studies), so the Kenyan branches should not be interpreted biologically. Kenyan and Ghanaian records were both recovered from nucleotide sequences, but the six Ghanaian records average only 0.67 extra changes, so the recovery method alone does not explain the Kenyan excess (small sample).
- Of the other 33 variable codons in the window, most differ in a single record. Three records contain a premature stop codon (codons 84 and 134), which points to sequencing or translation artefacts.

**Two records set aside for unusual residues (PX929349.1 and PX929368.1, both from Kenya, both recovered from nucleotide).** The alignment windows around the affected codons (45 to 66 and 159 to 170) contain no gaps and the flanking residues are identical to 3D7, so these are not misalignments: the translated sequences genuinely differ from 3D7 at these codons.

| Accession | Differences from 3D7 at the four codons | Haplotype |
|-----------|------------------------------------------|-----------|
| PX929349.1 | N51F and C59G, with S108N present and I164 unchanged | FGNI |
| PX929368.1 | N51I, C59R and S108N (triple mutant) plus I164M | IRNM |

Whether these are real variants, sequencing errors or other artefacts cannot be decided from the records alone. They are excluded from the frequency calculations and reported here for transparency. I164M is not the recognised I164L change, so adding PX929368.1 would not change any I164L count.

**Changes outside the four resistance codons, by study** (relative to the most common residue at each codon in codons 51 to 164):

| Study | Records | With at least one extra change | Mean extra changes per record |
|-------|---------|-------------------------------|-------------------------------|
| Kenya: persistent and circulating dhfr and dhps mutations | 22 | 86.4% | 3.36 |
| Nigeria: epidemiology and molecular characterization of SP resistance | 14 | 57.1% | 0.57 |
| Ghana: putative molecular markers | 6 | 50.0% | 0.67 |
| Nigeria: direct submission (2025) | 2 | 50.0% | 0.50 |
| Myanmar: molecular profiles of multiple antimalarial drug resistance markers | 60 | 11.7% | 0.13 |
| Nigeria: molecular determinants of SP resistance | 44 | 2.3% | 0.02 |
| Uganda: direct submission (UCSF) | 45 | 2.2% | 0.02 |
| Thailand: disparate patterns of natural selection on DHFR-TS | 60 | 0.0% | 0.00 |
| Nigeria: molecular epidemiology and evolution of drug-resistant gene | 60 | 0.0% | 0.00 |
| China: polymorphism of drug resistance genes dhfr and dhps | 54 | 0.0% | 0.00 |
| Cameroon: direct submission (2023) | 1 | 0.0% | 0.00 |

**Composition and coverage of the current data**

- Country tags with usable annotated records: Nigeria 120, Thailand 60, Myanmar 60, Uganda 57, China 54, Malawi 1, Cameroon 1. Recovered records added Kenya, Ghana and Uganda. "Africa" therefore means mainly Nigeria and Uganda, with smaller contributions from Kenya, Ghana and Cameroon.
- Largest contributing studies (records in the usable set): three studies with 60 records each, then 54, 45 (a direct submission from the University of California San Francisco with no linked paper), 44, 22, and several with 6 to 7. Two Nigerian study titles that differ only in capitalisation were merged (14 records) by lowercasing titles when grouping.
- Collection year is available for 122 of 166 African records (2014 to 2020), for **none** of the 120 Asian records, and for all 54 "Other" records (all 2013).

## Limitations

- **Convenience sample from public records.** Not a systematic or random sample, so no prevalence estimates and no population-level claims.
- **Records from the same study are not independent.** The confidence intervals treat every record as independent, so they are likely too narrow. Roughly half of all records come from the six largest studies. Asia is represented by two studies and "Other" by one, so regional and study effects cannot be separated for those groups. A cap of 10 records per study was used as a sensitivity check and repeated over 1,000 random draws, because a single draw can mislead (two single draws gave 30% and 50% for Asian I164L). The two Asian studies also differ strongly from each other, so their pooled figure should not be quoted.
- **First 60 records per country.** The expanded dataset takes the first records NCBI returns for each country. This truncates large studies (for example 60 of about 242 Thai records) and need not be representative: the Thai subset shows less IRNL than its paper describes. Country and region comparisons should be repeated with all records from each study.
- **Uneven geography.** Africa is mainly Nigeria and Uganda; several countries returned no records; Kenya and Ghana contribute few records after recovery.
- **Missing metadata.** 60 downloaded records have no country; year is missing for all Asian records and about a quarter of African ones, so no time trends or like-for-like period comparison. The Myanmar paper reports collection in 2015 and the Kenyan paper from November 2024 to January 2025, but these dates are not in the GenBank records.
- **"Other" (largely China).** The country tag is taken as submitted. The study titles for these records have not yet been checked, so no explanation for their origin is offered.
- **Recovered records** rely on six-frame translation and an identity filter that I chose; 34 of Kenya's 60 records failed it because they are *dhps* sequences, not *dhfr* (verified from their record descriptions).
- **Two unusual records** (FGNI and IRNM, both Kenya, both recovered from nucleotide) differ from 3D7 at codons outside the recognised resistance changes. Their alignments are clean, but it is unknown whether they are real variants or sequencing artefacts, so they are excluded from the frequency calculations.
- The two Asian studies are patient surveys (Myanmar, 2015; Thailand, symptomatic patients), not drug-susceptibility test sets. The laboratory isolates used in Stage 1 have no country tag and are not in the expanded dataset.
- **The tree is descriptive, not a reconstruction of ancestry.** It covers only 114 residues, resistance mutations can arise independently in different lineages, distances are simple proportions of differing residues, and many tips are single records with rare changes that may be sequencing artefacts. Rooting on 3D7 forces the least-mutated sequences towards the root. Branch lengths are short (the longest is about 9% difference). The Kenyan study carries far more extra changes per record than any other, so its long branches may not be biological.
- The window starts at codon 51, so codon 50 (scored for C50R in some studies) and codon 16 are not covered.
- Only *pfdhfr* is analysed. SP resistance also involves *pfdhps*, which is not covered.

## Roadmap

- [x] Set up repository, environment and NCBI access
- [x] Retrieve and verify the 3D7 reference
- [x] Stage 1: align 8 isolates to the reference and call mutations
- [x] Record data provenance for Stage 1
- [x] Expand the dataset with country-tagged records (up to 60 per country)
- [x] Recover Kenya and Ghana records without protein annotation
- [x] Per-study sensitivity check (cap at 10 records per study, single draw)
- [x] Set aside unusual haplotypes (FGNI, IRNM), both Kenyan records recovered from nucleotide
- [x] Repeat the capped comparison 1,000 times to get a range instead of a single draw, and tabulate results by study
- [x] Inspect the alignments of FGNI and IRNM (no misalignment found; kept out of frequencies and reported separately)
- [ ] Check the source studies for the "Other" (China) records
- [x] Frequency tables with 95% confidence intervals (by region, capped, and by study) and a haplotype figure by country
- [x] Reference-guided alignment (codons 51 to 164) and neighbour-joining tree rooted on 3D7
- [x] Check where extra changes outside the four codons are concentrated (the Kenyan study, not the recovered records as a whole)
- [x] Read the three main source papers (Myanmar, Thailand, Kenya) and compare with the subsets used
- [x] Inspect the Kenyan records: the dropped ones are *dhps*; the kept ones are *dhfr* with no ambiguous bases
- [ ] Check codon 108 in the Kenyan records and compare per-isolate calls with the paper's published dataset (Zenodo, per its data statement)
- [x] Confirm that the Myanmar records fall in accessions OM981569 to OM981663 (they are OM981604 to OM981663)
- [ ] Re-download all records for each country instead of the first 60, then rerun every analysis and update the numbers
- [ ] Optional: repeat the tree without the Kenyan study to confirm the other relationships hold
- [ ] Optional: colour the tree tips by haplotype and add a legend; drop stop-codon records and rerun
- [ ] Optional: map the four residues onto a PfDHFR-TS structure (for example PDB 4DPH)
- [ ] Clean the notebook so it reruns from top to bottom

## Repository contents

| File | Description |
|------|-------------|
| `01_pfdhfr_analysis.ipynb` | Analysis notebook (Google Colab) |
| `haplotypes_by_country.png` | Stacked bar chart of haplotype composition by country |
| `pfdhfr_tree.png` | Neighbour-joining tree of the 37 unique sequences in codons 51 to 164 |
| `data/` | Tree files (`pfdhfr_tree.nwk`, `tree_tips.csv`, `window_51_164_unique.fasta`), GenBank files (reference, isolates, expanded and by-country downloads) and the mutation tables generated by the notebook |
| `LICENSE` | MIT |

## How to run

1. Open `01_pfdhfr_analysis.ipynb` in Google Colab.
2. Run the first cell, which installs Biopython and sets your email address in `Entrez.email` (NCBI requires one).
3. Run the cells in order (Runtime, then Run all). Colab clears its files between sessions, so the notebook downloads the data again each time. NCBI results can change over time, so counts may differ slightly on later runs.

## Tools

Python, Biopython (Entrez, SeqIO, PairwiseAligner), pandas, statsmodels, matplotlib, Google Colab, Git/GitHub.

## References

- Yuthavong Y, et al. Malarial dihydrofolate reductase as a paradigm for drug development against a resistance-compromised target. *Proc Natl Acad Sci USA* 109:16823-16828 (2012). doi:10.1073/pnas.1204556109
- Understanding the pyrimethamine drug resistance mechanism via combined molecular dynamics and dynamic residue network analysis. PubMed Central article PMC7070769 (describes the stepwise single, double, triple (N51I+C59R+S108N and C59R+S108N+I164L) and quadruple mutants).
- Molecular profiles of multiple antimalarial drug resistance markers in *Plasmodium falciparum* and *Plasmodium vivax* in the Mandalay region, Myanmar. *Microorganisms* 10:2021 (2022). doi:10.3390/microorganisms10102021
- Persistent and circulating *Plasmodium falciparum* dhfr and dhps mutations in Busia County, Western Kenya. *Pathogens* 15:233 (2026).
- Contrasting evolutionary trajectories of pyrimethamine resistance in human and zoonotic malaria parasites. *Malaria Journal* 25:161 (2026). doi:10.1186/s12936-026-05841-z (probable source of the Thai records; identification not confirmed)
- Susceptibility of Southeast Asian *Plasmodium falciparum* isolates to P218. *Int J Antimicrob Agents* (2023), article 106838. Source study cited by the Stage 1 isolate records.

## About

Built by Josh (GitHub: Dukejnrs) as a first bioinformatics project while learning data science and bioinformatics. Feedback and suggestions are welcome through GitHub issues.

## License

MIT. See `LICENSE`.
