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
| Stage 2 (expanded) | NCBI nucleotide records for *P. falciparum* matching *dhfr* or dihydrofolate reductase, retrieved with Biopython Entrez for 19 countries (up to 1,000 records per country), with country taken from each record's own `country` tag |

**How the expanded dataset was built**

- A first search for the first 500 records returned entries with **no country or year in any record**, so it was abandoned for regional analysis.
- A first country-targeted run took only the first 60 records per country. It truncated large studies and gave a misleading picture of Asia (see Limitations), so the download was repeated for all records, up to 1,000 per country, and every analysis was rerun from the top of the notebook.
- Search terms match text anywhere in a record, so many downloaded records are not *dhfr* (for example *dhps* or *ama1* sequences) and the country label (the record's `country` tag) can differ from the country searched. Records without a country tag are excluded.
- Records were taken in NCBI's order and are whatever has been deposited, so this is a convenience sample.

**Records and exclusions**

- **1,411 records are usable** (all four codons covered, no unknown residue). Three of them (PX929349.1, PX929368.1, MK687986.1) were set aside because their residues at the four codons are not among the expected wild-type or resistant forms, leaving **1,408** for the frequency calculations.
- Records with invalid amino acid characters are skipped, and other unrecognised letters are replaced with X before alignment.
- Many Kenyan and Ghanaian records have no protein annotation. They were recovered by six-frame translation of the nucleotide sequence and kept only if the translation matched 3D7 at 80% identity or better over at least 40 residues.
- For Kenya, 152 records passed this filter and all of them are *dhfr*. The 594 that failed are 158 *dhps* records and 436 others (for example an *ama1* record), which is the correct outcome. The kept records have no ambiguous bases and are 361 to 594 nt long.
- Countries with usable records, and their number of source studies: Nigeria (5), Ghana (3), Kenya (3), Cameroon (2), Uganda (1), Thailand (1), Myanmar (1), China (1).

**Region assignment:** Africa (Nigeria, Ghana, Kenya, Uganda, Cameroon), Asia (Thailand, Myanmar), and "Other" for any other country tag (China, one study, in the current data). The other countries searched returned no usable records.

## Source studies

The three papers behind the largest Asian and Kenyan sources were read to see how their sequences were produced and whether the records used here resemble each paper's reported results.

**Myanmar: Mandalay region (95 records, the full set).** Molecular profiles of multiple antimalarial drug resistance markers in *P. falciparum* and *P. vivax*, Mandalay region, *Microorganisms* 2022. Finger-prick blood was collected in 2015 from patients before treatment, in four townships around Mandalay (low-transmission setting). There were 129 *P. falciparum* isolates; *pfdhfr* was amplified in 95 by nested PCR, cloned and Sanger-sequenced (at least three clones per fragment). The *pfdhfr* GenBank accessions are OM981569 to OM981663, and all 95 are in this analysis.

| Measure | Paper (n = 95) | This analysis (n = 95) |
|---------|----------------|------------------------|
| IRNI | 22.1% | 22.1% |
| I164L (any haplotype) | 71.6% | 71.6% |

Both agree exactly, which supports the alignment and calling pipeline. The paper also reports IRNL 47.4%, NRNL 24.2% and NRNI 5.3%; these have not yet been re-tabulated from the full set. The paper reports the collection year (2015), which is missing from the GenBank records.

**Thailand (241 records).** The GenBank records cite *Disparate patterns of natural selection on the dihydrofolate reductase-thymidylate synthase...*. The 241 records match the 241 *P. falciparum* patients with symptomatic malaria in the study published as *Contrasting evolutionary trajectories of pyrimethamine resistance in human and zoonotic malaria parasites*, *Malaria Journal* 2026, so this is probably the source, but the record title differs from the published title and the identification is not confirmed. The paper states that the quadruple mutant IRNL is common and indicates strong directional selection; the abstract page gives no frequencies. In the full data, I164L is 71.4% and IRNI 27.0%, which fits that description. The first 60 records, used in the earlier run, showed only 28.3% I164L, so that subset was not representative.

**Kenya: Busia County (22 usable records).** *Persistent and circulating Plasmodium falciparum dhfr and dhps mutations in Busia County, Western Kenya*, *Pathogens* 2026, 15, 233. Patients with symptomatic malaria at Matayos Sub-County Hospital were enrolled from November 2024 to January 2025 (66 enrolled, 61 with *dhfr* results). Targeted PCR and bidirectional Sanger sequencing were used; potential minor alleles were excluded and reads with more than 5% unresolved nucleotides were filtered out. Codons 50, 51, 59, 108 and 164 were scored. The paper reports (n = 61): N51I 85.2%, C59R 75.4%, S108N 32.8%, S108T 19.7% (always with N51I and C59R) and I164L 18.0% (only on an S108T background); the classical quadruple mutant (N51I, C59R, S108N, I164L) was not observed. It lists no GenBank accession numbers; its data statement points to a Zenodo record. The identification of the 22-record study (*Persistent and circulating...*) with this paper rests on the title.

**The records of this Kenyan study do not match the paper.** All 22 usable records carry N at codon 108 and none carry T, whereas the paper reports codon 108 mutated in 52.5% of isolates, so about 47.5% should be wild-type S, and reports I164L only with S108T (our two I164L records have N at 108). The records average 3.4 extra amino-acid changes each, and 86% have at least one. Of the study's 26 kept *dhfr* records, at least 24 carry N at codon 108, yet the paper reports S108N in only 20 of 61 isolates, so the records cannot all be among the isolates the paper describes. The records have no ambiguous bases. The codon 108 calls have not been checked in the alignments (only codons 45 to 66 and 159 to 170 were inspected, for two records). Possible causes, none tested: the deposited sequences differ from the analysed isolates, the six-frame translation introduced errors, or the records are mislabelled. Results from this study are treated as unreliable.

**The other two Kenyan studies (112 and 14 usable records)** were not compared with a paper. I164L occurs in both (8.0% and 28.6%), so I164L in Kenya does not depend on the suspect study.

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

**Stage 2, regional comparison (exploratory).** 1,411 records were usable; 3 were set aside for unusual residues, leaving 1,408 (Africa 935, Asia 336, Other 137). Read these figures together with the Source studies section.

| Region | n | IRNI, all records (95% CI) | I164L, all records (95% CI) | IRNI, capped at 10 per study (median, range over 1,000 draws) | I164L, capped (median, range) |
|--------|---|----------------------------|-----------------------------|---------------------------------------------------------------|-------------------------------|
| Africa | 935 | 84.2% (82-86) | 3.2% (2-5) | 80.7% (75.2-86.2) | 4.6% (2.8-7.3) |
| Asia | 336 | 25.6% (21-31) | 71.4% (66-76) | 25.0% (10-45) | 70.0% (50-90) |
| Other | 137 | 81.8% (74-87) | 0.0% (0-3) | 80.0% (59.8-100) | 0.0% (0-0) |

The first interval in each pair is a Wilson 95% confidence interval that treats every record as independent. The capped ranges are the 2.5th to 97.5th percentile of the regional share across 1,000 random draws of at most 10 records per study (titles lowercased to merge near-duplicates; about 139 records per draw: Africa 109, Asia 20, Other 10). They show sampling variation among records, not a confidence interval for any population. Asia has only two studies and Other one, so their capped figures rest on 20 and 10 records and say little; the cap is informative only for Africa.

**Results by study (usable records).**

| Region | Country | Study | n | IRNI | I164L |
|--------|---------|-------|---|------|-------|
| Africa | Nigeria | Molecular determinants of sulphadoxine-pyrimethamine resistance | 246 | 94.3% | 0.4% |
| Africa | Uganda | Direct submission, University of California San Francisco (no linked paper) | 208 | 81.2% | 6.7% |
| Africa | Ghana | Epidemiology of antimalarial drug resistance in the reservoir of asymptomatic *P. falciparum* | 170 | 70.6% | 0.0% |
| Africa | Kenya | Regional variation in SP resistance genotypes and haplotypes | 112 | 91.1% | 8.0% |
| Africa | Nigeria | Molecular epidemiology and evolution of drug-resistant gene | 86 | 90.7% | 0.0% |
| Africa | Ghana | In vitro susceptibility profile of *P. falciparum* clinical isolates | 29 | 89.7% | 0.0% |
| Africa | Cameroon | Sequence variations in the genes encoding DHPS and DHFR | 25 | 52.0% | 0.0% |
| Africa | Kenya | Persistent and circulating *P. falciparum* dhfr and dhps mutations | 22 | 86.4% | 9.1% |
| Africa | Kenya | *P. falciparum* dhfr and dhps mutations are associated... | 14 | 35.7% | 28.6% |
| Africa | Nigeria | Epidemiology and molecular characterization of SP resistance | 14 | 100% | 0.0% |
| Africa | Ghana | Putative molecular markers of *P. falciparum* resistance | 6 | 100% | 0.0% |
| Africa | Nigeria | Direct submission (2025), Central Research Laboratory | 2 | 100% | 0.0% |
| Africa | Cameroon | Direct submission (2023), ICMR | 1 | 100% | 0.0% |
| Asia | Thailand | Disparate patterns of natural selection on DHFR-TS | 241 | 27.0% | 71.4% |
| Asia | Myanmar | Molecular profiles of multiple antimalarial drug resistance markers | 95 | 22.1% | 71.6% |
| Other | China | Polymorphism of drug resistance genes dhfr and dhps | 137 | 81.8% | 0.0% |

Studies by country: Nigeria 348 records, Uganda 208, Ghana 205, Kenya 148, Cameroon 26.

**What the checks show**

- **The first-60 run misled for Asia.** It gave Asian I164L of about 48% and made Thailand (28.3%) look very different from Myanmar (68.3%). With all records, Thailand is 71.4% and Myanmar 71.6%, and IRNI is 27.0% and 22.1%. The two Asian studies now agree closely. The truncation, not biology, produced the earlier difference.
- **Africa is mostly triple mutant but varies a lot between studies.** IRNI runs from 35.7% (a 14-record Kenyan study) and 52.0% (Cameroon) to 94.3% (the largest Nigerian study), and the 170-record Ghanaian study is 70.6%. One pooled figure hides this.
- **I164L in Africa is rare (30 of 935 records) and sits in a few studies:** Uganda 14 of 208, Kenya 9 of 112, 2 of 22 and 4 of 14, and one Nigerian record out of 246. None in the Ghanaian or Cameroonian studies. This is four East African studies against the rest, which are different designs and years, so the data cannot say whether East and West Africa really differ. The Kenyan I164L records are not confined to the study that fails the paper check.
- **The capped draw raises African I164L slightly** (4.6%, 2.8 to 7.3, against 3.2% for all records) because the studies that carry it are small or mid-sized, so capping the large studies gives them more weight.
- **A single capped draw can mislead.** In the earlier run two separate single draws gave 30% and 50% for Asian I164L; the 1,000-draw range is the figure to use.
- **"Other" is one study** (137 records tagged China, none with I164L) and is a single study's result, not a region.
- **The Wilson intervals are too narrow.** They treat every record as independent, but the six largest studies supply about 79% of the usable records.

**Haplotypes in the two Asian studies.** In the full data, I164L carriers are 68 of 95 in Myanmar and 172 of 241 in Thailand, and IRNI carriers are 21 of 95 and 65 of 241. The split of I164L between IRNL and NRNL (C59R + S108N + I164L without N51I, a recognised highly resistant triple mutant) was found only in the Myanmar study in the earlier first-60 run; the full-data counts per haplotype are being added.

**Figure: haplotype composition by country** (countries with at least 5 usable records; the regional chart was dropped because pooling hides differences between studies).

![Haplotypes by country](haplotypes_by_country.png)

**Neighbour-joining tree of codons 51 to 164.** The tree was rebuilt on the full dataset (reference-guided alignment, identical sequences collapsed, rooted on 3D7; see Methods). The figure is in `pfdhfr_tree.png`.

![Neighbour-joining tree of codons 51 to 164](pfdhfr_tree.png)

In the first-60 run the order from the root was wild-type (NCSI, 3D7), then the N51I + S108N double mutant (ICNI), then the triple mutants (IRNI), then the I164L haplotypes (IRNL, NRNL), as expected for stepwise accumulation of resistance mutations. The counts for the full-data tree (number of unique sequences, size of the largest cluster) are being added.

**Three records set aside for unusual residues.** Two are from Kenya (PX929349.1, PX929368.1, both recovered from nucleotide); the third is from Ghana (MK687986.1), from a different submission. For the two Kenyan records, the alignment windows around the affected codons (45 to 66 and 159 to 170) contain no gaps and the flanking residues are identical to 3D7, so these are not misalignments. The Ghanaian record has not been inspected.

| Accession | Country | Differences from 3D7 at the four codons | Haplotype |
|-----------|---------|------------------------------------------|-----------|
| PX929349.1 | Kenya | N51F and C59G, with S108N present and I164 unchanged | FGNI |
| PX929368.1 | Kenya | N51I, C59R and S108N (triple mutant) plus I164M | IRNM |
| MK687986.1 | Ghana | IRNM (I164M) | IRNM |

I164M now appears in two independent submissions (Kenya and Ghana), so a rare real variant is possible, but sequencing error cannot be excluded from the records alone. All three are excluded from the frequency calculations and reported here for transparency. I164M is not the recognised I164L change, so adding them would not change any I164L count.

**Changes outside the four resistance codons.** In the first-60 run, the 22-record Kenyan study (*Persistent and circulating...*) averaged 3.4 changes outside the four codons per record, with 86% of its records carrying at least one, against 0 to 0.13 in the large studies. The 22 records are the same in the full data. A table for all studies on the full data is being added.

## Limitations

- **Convenience sample from public records.** Not a systematic or random sample, so no prevalence estimates and no population-level claims.
- **Records from the same study are not independent.** The confidence intervals treat every record as independent, so they are too narrow. The six largest studies supply about 79% of usable records. Asia is represented by two studies and "Other" by one, so regional and study effects cannot be separated for those groups. A cap of 10 records per study was used as a sensitivity check and repeated over 1,000 random draws, because a single draw can mislead.
- **Truncation changes conclusions.** The first run took only the first 60 records per country and gave a very different picture of Asia (Thailand 28% I164L, now 71%). The final run uses up to 1,000 records per country; this was not checked against the total number of records on NCBI for each country, so some truncation could remain for countries with more than 1,000.
- **Uneven geography.** Africa is Nigeria 348 records, Uganda 208, Ghana 205, Kenya 148 and Cameroon 26. Several countries searched returned no usable records, and Asia is two countries.
- **Missing metadata.** Year was not re-tabulated on the full data; it was missing for all Asian records and about a quarter of African records in the first run, so no time trends or like-for-like period comparison are made. The Myanmar paper reports collection in 2015 and the Kenyan paper from November 2024 to January 2025, but these dates are not in the GenBank records.
- **"Other" (China).** The country tag is taken as submitted and the study behind these records has not been checked against a paper.
- **Recovered records** rely on six-frame translation and an identity filter that I chose. Many Kenyan records had no protein annotation and were recovered this way.
- **One Kenyan study does not match its source paper** (22 records; see Source studies), and its records carry far more extra changes than the others in the first run. Its results are unreliable.
- **Three unusual records** (FGNI and IRNM from Kenya, IRNM from Ghana) differ from 3D7 at the four codons outside the recognised changes. It is unknown whether they are real variants or sequencing artefacts, so they are excluded from the frequency calculations. The rule that sets them aside (expected residues only) also excludes rare but real variants.
- The two Asian studies are patient surveys (Myanmar, 2015; Thailand, symptomatic patients), not drug-susceptibility test sets. The laboratory isolates used in Stage 1 have no country tag and are not in the expanded dataset.
- **The tree is descriptive, not a reconstruction of ancestry.** It covers only 114 residues, resistance mutations can arise independently in different lineages, distances are simple proportions of differing residues, and many tips are single records with rare changes that may be sequencing artefacts. Rooting on 3D7 forces the least-mutated sequences towards the root.
- The window starts at codon 51, so codon 50 (scored for C50R in some studies) and codon 16 are not covered.
- Only *pfdhfr* is analysed. SP resistance also involves *pfdhps*, which is not covered.

## Roadmap

- [x] Set up repository, environment and NCBI access
- [x] Retrieve and verify the 3D7 reference
- [x] Stage 1: align 8 isolates to the reference and call mutations
- [x] Record data provenance for Stage 1
- [x] Expand the dataset with country-tagged records
- [x] Recover Kenya and Ghana records without protein annotation
- [x] Per-study sensitivity check (cap at 10 records per study, 1,000 draws)
- [x] Frequency tables with 95% confidence intervals, a per-study table and a haplotype figure by country
- [x] Reference-guided alignment (codons 51 to 164) and neighbour-joining tree rooted on 3D7
- [x] Read the three main source papers (Myanmar, Thailand, Kenya) and compare with the records
- [x] Confirm the Myanmar records (all 95, OM981569 to OM981663; IRNI and I164L match the paper exactly)
- [x] Inspect the Kenyan records: the dropped ones are *dhps* or other genes; the kept ones are *dhfr* with no ambiguous bases
- [x] Re-download all records per country (up to 1,000) and rerun the whole notebook from the top
- [ ] Add full-data counts: haplotypes per Asian study, tree summary, extra changes by study
- [ ] Check codon 108 in the Kenyan study and compare per-isolate calls with the paper's dataset (Zenodo, per its data statement)
- [ ] Inspect the alignment of the Ghanaian IRNM record (MK687986.1)
- [ ] Check the source study for the "Other" (China) records
- [ ] Optional: repeat the tree without the suspect Kenyan study
- [ ] Optional: colour the tree tips by haplotype and add a legend
- [ ] Optional: map the four residues onto a PfDHFR-TS structure (for example PDB 4DPH)

## Repository contents

| File | Description |
|------|-------------|
| `01_pfdhfr_analysis.ipynb` | Analysis notebook (Google Colab) |
| `haplotypes_by_country.png` | Stacked bar chart of haplotype composition by country |
| `pfdhfr_tree.png` | Neighbour-joining tree of the unique sequences in codons 51 to 164 |
| `data/` | Tree files (`pfdhfr_tree.nwk`, `tree_tips.csv`, `window_51_164_unique.fasta`), GenBank files (reference, isolates, expanded and by-country downloads) and the mutation tables generated by the notebook |
| `LICENSE` | MIT |

## How to run

1. Open `01_pfdhfr_analysis.ipynb` in Google Colab.
2. Run the first cell, which installs Biopython and sets your email address in `Entrez.email` (NCBI requires one).
3. Run the cells in order (Runtime, then Run all). Colab clears its files between sessions, so the notebook downloads the data again each time (about 2,700 records, a few minutes). NCBI results can change over time, so counts may differ slightly on later runs.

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
