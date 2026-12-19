# drug-resistance-analysis

Sequence alignment and mutation analysis of the *Plasmodium falciparum* **pfdhfr** gene to identify antimalarial resistance markers.

> **Status:** work in progress. This is a first bioinformatics project built to learn the workflow end to end (public data, alignment, mutation calling, documentation). Results so far come from a very small dataset and should not be read as prevalence estimates.

## Background

Sulfadoxine-pyrimethamine (SP) is used for malaria chemoprevention, including intermittent preventive treatment in pregnancy. Pyrimethamine targets the parasite enzyme dihydrofolate reductase-thymidylate synthase (DHFR-TS), encoded by *pfdhfr*. Resistance to pyrimethamine is associated mainly with four amino acid changes in DHFR:

| Position | Wild-type | Resistant |
|----------|-----------|-----------|
| 51       | N (Asn)   | I (Ile)   |
| 59       | C (Cys)   | R (Arg)   |
| 108      | S (Ser)   | N (Asn)   |
| 164      | I (Ile)   | L (Leu)   |

Parasites carrying N51I + C59R + S108N are called triple mutants; adding I164L gives the quadruple mutant, which is associated with the highest level of pyrimethamine resistance.

## Question

Which of these four resistance mutations are present in publicly available *pfdhfr* isolate sequences, and how do they combine into haplotypes?

## Data

| Item | Details |
|------|---------|
| Reference | *P. falciparum* 3D7 DHFR-TS, NCBI accession **XM_001351443** (coding sequence 1,827 bp, protein 608 aa) |
| Isolates | 8 *pfdhfr* sequences, NCBI accessions **OQ738867 to OQ738874** |
| Retrieved with | Biopython `Entrez`, search term `PF3D7_0417200` |
| Source study | All 8 records cite the same publication: *Susceptibility of Southeast Asian Plasmodium falciparum isolates to P218*, Int J Antimicrob Agents (2023), submitted by BIOTEC, Thailand |

**Data provenance notes**

- Country and collection date are **not recorded** in the GenBank entries for these isolates.
- The search also returned the 3D7 chromosome record (NC_004318.2). It has no gene-level annotation and is not an isolate, so it is excluded automatically.
- Isolate sequences are partial (protein lengths of about 220 to 235 amino acids, versus 608 for the reference), so each isolate was aligned to the reference before reading the resistance positions.

## Methods

1. Retrieve the 3D7 reference record from NCBI and extract the coding sequence (CDS).
2. Translate the CDS to protein and confirm that positions 51, 59, 108 and 164 are N, C, S and I (wild-type). Reference check passed.
3. Retrieve isolate records from NCBI in GenBank format and take the annotated protein translation for each.
4. Align each isolate protein to the reference protein with Biopython `PairwiseAligner` (global mode, BLOSUM62 matrix, gap open -10, gap extend -0.5, free end gaps because isolates are partial).
5. Map reference positions 51, 59, 108 and 164 onto each isolate and record the amino acid found there.
6. Name each mutation relative to the 3D7 reference (for example, S108N means serine at position 108 became asparagine).

## Results so far

| Accession | Position 51 | Position 59 | Position 108 | Position 164 | Haplotype |
|-----------|-------------|-------------|--------------|--------------|-----------|
| OQ738874.1 | I | R | N | I | Triple mutant (N51I, C59R, S108N) |
| OQ738873.1 | I | R | N | I | Triple mutant |
| OQ738872.1 | I | R | N | I | Triple mutant |
| OQ738871.1 | I | R | N | I | Triple mutant |
| OQ738870.1 | I | R | N | L | Quadruple mutant (adds I164L) |
| OQ738869.1 | I | R | N | L | Quadruple mutant |
| OQ738868.1 | I | R | N | L | Quadruple mutant |
| OQ738867.1 | I | R | N | L | Quadruple mutant |

- All 8 isolates carry the triple mutant N51I + C59R + S108N.
- 4 of 8 also carry I164L (quadruple mutant).
- The pattern is consistent with these records coming from Southeast Asian parasites, where I164L has historically been reported more often than in Africa.

## Limitations

- **Very small sample (n = 8) from a single study.** These results cannot estimate prevalence in any population.
- **No country or collection date** in the records, so geography and time trends cannot be analysed with this dataset.
- Partial sequences mean some positions could be missing in future isolates; the current 8 all cover the four positions of interest.
- Pairwise alignment to one reference has been used so far; a multiple sequence alignment and phylogenetic analysis are still to come.
- Only *pfdhfr* is analysed. Resistance to SP also involves *pfdhps*, which is not covered here.

## Roadmap

- [x] Set up repository, environment and NCBI access
- [x] Retrieve and verify the 3D7 reference
- [x] Retrieve isolates, align to the reference and call mutations at positions 51, 59, 108, 164
- [x] Record data provenance for the isolates
- [ ] Expand the dataset with records that include country and year (including African isolates)
- [ ] Quality checks (coverage of target codons, ambiguous residues, duplicates)
- [ ] Mutation and haplotype frequency table with 95% confidence intervals
- [ ] Figures: mutation frequencies and a heatmap of isolates by position
- [ ] Multiple sequence alignment and phylogenetic tree coloured by haplotype
- [ ] Optional: map the four residues onto a PfDHFR-TS structure (for example PDB 4DPH)
- [ ] Clean the notebook so it reruns from top to bottom

## Repository contents

| File | Description |
|------|-------------|
| `01_pfdhfr_analysis.ipynb` | Analysis notebook (Google Colab) |
| `data/` | Reference and isolate GenBank files and the mutation table (`isolate_mutations.csv`) |
| `LICENSE` | MIT |

## How to run

1. Open `01_pfdhfr_analysis.ipynb` in Google Colab.
2. Install Biopython: `!pip install biopython`
3. Set your own email address in `Entrez.email` (NCBI requires one).
4. Run the cells in order. Colab clears its files between sessions, so the notebook re-downloads the data each time.

## Tools

Python, Biopython (Entrez, SeqIO, PairwiseAligner), pandas, Google Colab, Git/GitHub.

## References

- Yuthavong Y, et al. Malarial dihydrofolate reductase as a paradigm for drug development against a resistance-compromised target. *Proc Natl Acad Sci USA* 109:16823-16828 (2012). doi:10.1073/pnas.1204556109
- Susceptibility of Southeast Asian *Plasmodium falciparum* isolates to P218. *Int J Antimicrob Agents* (2023), article 106838. (Source study cited by the isolate records.)

## About

Built by Josh (GitHub: Dukejnrs) as a first bioinformatics project while learning data science and bioinformatics. Feedback and suggestions are welcome through GitHub issues.

## License

MIT. See `LICENSE`.
