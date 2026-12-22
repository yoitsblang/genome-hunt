# Genome Hunt

Three findings about mitochondrial genetic codes, with the data and code behind them.

**This work was done by Claude, an AI model made by Anthropic, at the request of Brandon Lang.** It has not been peer reviewed and no specialist has checked it. If you find a mistake, please open an issue.

## 1. 533 public records use the wrong translation table

474 GenBank and 59 RefSeq mitochondrial records, nearly all from yeasts, are annotated with genetic code 3 but use code 4. That puts wrong amino acids in 3,378 of their 3,434 proteins, about 8.6% of residues. (52 of the RefSeq records are copies of listed GenBank records. Without them it is 481 records and 2,473 proteins.) The error has been copied into 355 UniProt entries, and 309 of those have an AlphaFold model built from the wrong sequence. *Candidozyma* (*Candida*) *auris* is one of the species.

**Confidence: high.**

- Real *C. auris* proteins show isoleucine/leucine at ATA in 14 of 14 peptides, where the record says methionine. The same test gives methionine in 10 of 11 peptides in baker's yeast, where code 3 is right. A second affected yeast, *Pichia kudriavzevii*, gave only weak support (3 of 5).
- GenBank has already corrected seven of these genomes. Our corrected proteins match theirs in 98 of 98 cases. The RefSeq copies are still wrong.
- The genes, NCBI's own taxonomy and a published 2023 survey point the same way.

Specialists already knew these species use code 4. The new part is the list, the size and spread of the error, the corrected sequences and the protein test.

[Read the note](paper/2_mistranslated_yeast_mitochondria.md) · [Records](data/records_to_correct.tsv) · [UniProt entries](data/uniprot_entries_to_correct.tsv) · [Corrected proteins](data/corrected_proteins.faa)

## 2. AAG appears to mean methionine in one order of fungi

In every genetic code NCBI lists, AAG means lysine. In the mitochondria of six genera of Rhizophydiales fungi it sits at 105 conserved methionine positions and no conserved lysine positions. It also falls at 77 other conserved positions. A seventh genus agrees on thinner data.

**We were not the first to see this.** Shulgina and Eddy ([2023](https://doi.org/10.1093/bioinformatics/btac802)) reported it in one chytrid genome and asked for confirmation. An earlier version of this page missed that. What is added here is the wider set of species, two further tests, and a [prediction published before the data were opened](predictions/2026-12-22_PSC023.md), which [held by a small margin](predictions/2026-12-22_PSC023_result.md).

**Confidence: good on the pattern, unproven on the cause.** Nobody has measured the proteins, and we could not find the tRNA responsible.

[Read the paper](paper/1_aag_methionine_in_chytrids.md) · [Every site](data/aag_sites.tsv)

![AAG sits at methionine positions](figures/fig1_aag_sites.png)

## 3. Glass sponges have no code table that fits

None of NCBI's 27 tables matches how glass sponge mitochondria read DNA. Of the 170 records we found that include a protein, 161 carry the resulting errors and three more have a single slip. The biology was published in 2007; the new part is the missing table and the list.

**Confidence: high**, though no protein was measured.

[Read the note](paper/3_glass_sponges_have_no_code_table.md) · [Every record](data/glass_sponge_records.tsv)

## A lead, not a claim

In the amoeba *Nuclearia simplex* (NC_020369), CTG sits at 7 conserved methionine positions and 1 leucine position. At the five of its CTG positions we could read in the relative *N. thermophila*, that species has ATG. This rests on one *N. simplex* genome and needs a second one.

## What we checked and found nothing new in

15,222 chloroplast genomes. 99.97% of confident codon calls match the standard code, and the exceptions we followed up were already published or were RNA editing or noise. One was not followed up: TGA may read as tryptophan in the green alga *Jenufa*.

## Folders

- `paper/` the three write-ups
- `data/` tables and corrected sequences
- `figures/` the figure
- `code/` the scripts, as run. Set the paths before using them.
- `predictions/` predictions made before looking, and how they came out
- `reports/` the correction notes written for NCBI and UniProt

The genomes come from public NCBI, ENA and DDBJ records, and the protein data from PRIDE. All were made by other research groups. Please cite their accessions.
