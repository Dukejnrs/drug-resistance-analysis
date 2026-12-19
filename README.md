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
- **Kenya and Ghana records had no protein annotation** (Kenya 60 tagged, Ghana 6, with 0 annotated proteins). They were recovered by six-frame translation of the nucleotide sequence and kept only if the translation matched 3D7 at 80% identity or better over at least 40 residues. This recovered **35 records (30 usable)**: Kenya 26, Ghana 6, Uganda 3. Of Kenya's 60 tagged records, 34 did not pass the filter; the reason has not been verified.
- Recovered haplotypes were IRNI (25), IRNL (2), and single records of FGNI, ICNI and IRNM. FGNI and IRNM contain residues not known as resistance changes and may be misalignments; they are being treated as unverified.

**Region assignment:** Africa (Nigeria, Ghana, Kenya, Uganda, Senegal, Cameroon, Malawi, Mozambique, Gabon, Tanzania, Mali), Asia (Thailand, Cambodia, Myanmar, Vietnam, Laos), South America (Peru, Colombia, Brazil), and "Other" for any other country tag (largely China in the current data).

## Methods

1. Retrieve the 3D7 reference from NCBI, extract the coding sequence (CDS), translate it, and confirm the four reference residues.
2. Retrieve isolate records in GenBank format. Use the annotated protein translation when available; otherwise translate the nucleotide sequence in six frames and keep the best match to 3D7 under the identity filter above.
3. Replace unrecognised amino acid letters with X before alignment.
4. Align each protein to the reference with Biopython `PairwiseAligner` (global mode, BLOSUM62, gap open -10, gap extend -0.5, free end gaps because most records are partial).
5. Map reference positions 51, 59, 108 and 164 onto each sequence, record the residue found, and build the four-letter haplotype.
6. Mark a record "usable" if all four positions are covered and none is X.
7. Calculate the share of records with each haplotype or mutation per region, with 95% Wilson confidence intervals.
8. Sensitivity check (in progress): repeat the regional comparison after capping each source study at 10 records, to test whether a few large studies drive the pattern.

## Results so far

**Stage 1 (pipeline test, n = 8).** All 8 Southeast Asian isolates carry N51I + C59R + S108N, and 4 of the 8 also carry I164L. This confirmed that the pipeline works; the sample is too small and too narrow to say anything about a population.

**Stage 2, preliminary regional comparison.** Annotated-protein records only, before Kenya and Ghana recovery and before the per-study check:

| Region | n usable | Triple mutant IRNI (95% CI) | I164L present (95% CI) |
|--------|----------|-----------------------------|------------------------|
| Africa | 166 | 91.6% (86-95) | 1.2% (0-4) |
| Asia | 120 | 48.3% (40-57) | 48.3% (40-57) |
| Other | 54 | 77.8% (65-87) | 0.0% (0-7) |

- In the African records almost every sequence is the triple mutant and I164L is nearly absent.
- About half of the Asian records carry I164L; the haplotype NRNL (C59R + S108N + I164L, without N51I) appears only among Asian records.
- These figures will be updated after the recovered records and the per-study sensitivity check are included.

**Composition and coverage of the current data**

- Country tags with usable annotated records: Nigeria 120, Thailand 60, Myanmar 60, Uganda 57, China 54, Malawi 1, Cameroon 1. "Africa" therefore means mainly Nigeria and Uganda.
- Collection year is available for 122 of 166 African records (2014 to 2020), for **none** of the 120 Asian records, and for all 54 "Other" records (all 2013).

## Limitations

- **Convenience sample from public records.** Not a systematic or random sample, so no prevalence estimates and no population-level claims.
- **Records from the same study are not independent.** The confidence intervals treat every record as independent, so they are likely too narrow. A per-study cap check is being done.
- **Uneven geography.** Africa is mainly Nigeria and Uganda; several countries returned no records; Kenya and Ghana contribute few records after recovery.
- **Missing metadata.** 60 downloaded records have no country; year is missing for all Asian records and about a quarter of African ones, so no time trends or like-for-like period comparison.
- **"Other" (largely China).** The country tag is taken as submitted. The study titles for these records have not yet been checked, so no explanation for their origin is offered.
- **Recovered records** rely on six-frame translation and an identity filter that I chose; 34 of Kenya's 60 records failed it for reasons not yet verified.
- **Unusual haplotypes** (for example FGNI, IRNM) are unverified and set aside from frequency calculations until checked.
- Some Asian records may come from drug-susceptibility testing sets rather than random field samples.
- Only *pfdhfr* is analysed. SP resistance also involves *pfdhps*, which is not covered.

## Roadmap

- [x] Set up repository, environment and NCBI access
- [x] Retrieve and verify the 3D7 reference
- [x] Stage 1: align 8 isolates to the reference and call mutations
- [x] Record data provenance for Stage 1
- [x] Expand the dataset with country-tagged records (up to 60 per country)
- [x] Recover Kenya and Ghana records without protein annotation
- [ ] Per-study sensitivity check (cap at 10 records per study)
- [ ] Verify or exclude unusual haplotypes (FGNI, IRNM) by inspecting the alignments
- [ ] Check the source studies for the "Other" (China) records
- [ ] Final frequency table with 95% confidence intervals and a haplotype figure by region
- [ ] Multiple sequence alignment and phylogenetic tree coloured by haplotype
- [ ] Optional: map the four residues onto a PfDHFR-TS structure (for example PDB 4DPH)
- [ ] Clean the notebook so it reruns from top to bottom

## Repository contents

| File | Description |
|------|-------------|
| `01_pfdhfr_analysis.ipynb` | Analysis notebook (Google Colab) |
| `data/` | GenBank files (reference, isolates, expanded and by-country downloads) and the mutation tables generated by the notebook |
| `LICENSE` | MIT |

## How to run

1. Open `01_pfdhfr_analysis.ipynb` in Google Colab.
2. Run the first cell, which installs Biopython and sets your email address in `Entrez.email` (NCBI requires one).
3. Run the cells in order (Runtime, then Run all). Colab clears its files between sessions, so the notebook downloads the data again each time. NCBI results can change over time, so counts may differ slightly on later runs.

## Tools

Python, Biopython (Entrez, SeqIO, PairwiseAligner), pandas, statsmodels, matplotlib, Google Colab, Git/GitHub.

## References

- Yuthavong Y, et al. Malarial dihydrofolate reductase as a paradigm for drug development against a resistance-compromised target. *Proc Natl Acad Sci USA* 109:16823-16828 (2012). doi:10.1073/pnas.1204556109
- Susceptibility of Southeast Asian *Plasmodium falciparum* isolates to P218. *Int J Antimicrob Agents* (2023), article 106838. Source study cited by the Stage 1 isolate records.

## About

Built by Josh (GitHub: Dukejnrs) as a first bioinformatics project while learning data science and bioinformatics. Feedback and suggestions are welcome through GitHub issues.

## License

MIT. See `LICENSE`.
