# 533 public records translate yeast mitochondrial genes with the wrong genetic code

**Status:** data note, not peer reviewed.
**Who did it:** the analysis and text were produced by Claude, an AI model made by Anthropic, working at the request of Brandon Lang. No specialist has checked it. Corrections are welcome.
**Date:** 22 December 2026. All records were read from NCBI, UniProt, AlphaFold DB and PRIDE on that day.

## Summary

533 mitochondrial records (474 in GenBank, 59 in RefSeq) from 240 named organisms are annotated with NCBI translation table 3, but the evidence says they use table 4. All are yeasts except one red alga. Table 3 reads ATA as methionine and CTN as threonine. Table 4 reads them as isoleucine and leucine.

As a result, **3,378 of the 3,434 proteins in these records contain wrong amino acids: 84,011 of 972,087 residues, or 8.6%**. 52 of the RefSeq records are copies of GenBank records that are also listed. Counting each of those once leaves 481 records, 2,473 wrong proteins and 59,138 wrong residues. 198 of the 533 records are longer than 10,000 bases, and 314 are short fragments under 1,000. The species include *Candidozyma* (*Candida*) *auris*, a drug-resistant human pathogen.

The DNA sequences are not in question. Only the translation step is wrong.

## Five lines of evidence

### 1. Real proteins

We searched public mass-spectrometry data against each species' proteins. The mitochondrial proteins were written with every ATA as each of the 20 amino acids, and every CTN likewise, so the spectra could choose. Isoleucine and leucine have the same mass and cannot be told apart.

| Species | Record says | Data | ATA read as (peptides) | CTN read as (peptides) |
|---|---|---|---|---|
| *Candidozyma auris* | 3, disputed | PXD048342, 2 runs | Ile/Leu 14 of 14 | Leu 2 of 2 |
| *Pichia kudriavzevii* (weak data) | 3, disputed | PXD048012, 2 runs | Ile/Leu 3 of 5, Trp 1, Ala 1 | none found |
| *Yarrowia lipolytica* | 4, accepted | PXD033522, 2 runs | Ile/Leu 2 of 2 | none found |
| *Saccharomyces cerevisiae* | 3, accepted | PXD058585, 3 runs | Met 10 of 11, Glu 1 | Thr 4 of 4 |

The method returns methionine and threonine in baker's yeast, where table 3 is right, so it shows no sign of favouring table 4. Two of the three baker's yeast runs were nearly empty, so that control rests on one run. In *C. auris* no accepted peptide carried methionine at ATA or threonine at CTN.

A match counted only if it scored above every decoy (reversed) sequence in the mitochondrial group and beat its runner-up by at least 4. Scores were lowered for precursor mass error. Some peptides overlap: the four baker's yeast CTN peptides cover three sites, and three of its ATA peptides cover the same site in VAR1.

Three peptides fit neither code. They scored low in their sets, and we treat them as misreads. The *P. kudriavzevii* data has low-resolution fragments and is only weak support. Without the mass-error term its count is 3 of 7.

One more species gave a result that looks odd at first. In *Ogataea polymorpha* (PXD050324) the one accepted peptide has valine where the reference genome, NC_014805, has ATA. That reference comes from strain DL-1. The other *O. polymorpha* records we checked have GTT there, which is valine in every code, so this peptide says nothing about ATA. A run from *Magnusiomyces capitatus* (PXD043413) gave too few mitochondrial matches to use.

### 2. GenBank has already corrected seven of these genomes

Seven *Metschnikowia* originals were changed from table 3 to table 4 on 15 April 2025. Their RefSeq copies still use table 3. The DNA is identical in each pair. **Our corrected proteins, made without knowing about this change, are identical to GenBank's in 98 of 98 cases.** NCBI lists the old protein versions, such as QMQ98318.1, as replaced.

| RefSeq, still table 3 | GenBank original, now table 4 | Species |
|---|---|---|
| NC_050338 | MT442054 | *M. drakensbergensis* |
| NC_050339 | MT442056 | *M. proteae* |
| NC_050340 | MT442058 | *M. hawaiiensis* |
| NC_050341 | MT442060 | *M. continentalis* |
| NC_050342 | MT442062 | *M. dekortorum* |
| NC_050343 | MT442067 | *M. agaves* |
| NC_050344 | MT442069 | *M. cerradonensis* |

### 3. The genes themselves

At strongly conserved positions in the 474 GenBank records, ATA falls on methionine 235 times, isoleucine 3,394 and leucine 2,206. CTN falls on leucine 2,387 times and threonine 5 times. In other fungi with ordinary codes, ATA splits 4% Met, 57% Ile and 39% Leu, almost the same as here. In Saccharomycetaceae, the family of baker's yeast, ATA falls on methionine 48 times, leucine 34 and isoleucine once.

### 4. NCBI's own taxonomy

NCBI Taxonomy lists mitochondrial code 4 for 524 of the 533 records. For the other nine, the genes point to table 4 while the taxonomy entry says 3 or 1. The table marks these `genes only`.

### 5. A published survey

Wolters and colleagues (2023) estimated a code for each species in their survey with the program Codetta. Of the 58 RefSeq records in our first pass, 35 match a species there by name and at least 5 more by an older name. All are assigned table 4. This is weaker support than it sounds: they used table 3 where the CTN change was supported and table 4 for most others, so it is not a separate test of ATA.

## Does it matter?

The biology was already known, and specialists correct for it. The problem is for anyone who takes the stored proteins as they are.

- **UniProt:** 355 entries from 99 species contain wrong residues, 8,573 in all. 21 are reviewed (Swiss-Prot) entries, 18 of them from *Debaryomyces hansenii*.
- **AlphaFold DB:** 309 of those 355 entries have a structure model, and every one was built from the mistranslated sequence.
- **Published work:** one shared result file (TGR_11433) from a 2024 proteomics study of *P. kudriavzevii* (PXD048012) lists 11 of the 14 mistranslated proteins from that species' mitochondrial genome. A second file we checked lists 3. Peptides that span an ATA or CTN codon cannot be found with such a database. We did not test whether this affects any result in that study, and nothing here suggests its conclusions are wrong.

We have not found a case where the error led to a wrong conclusion.

## What is and isn't new

- Gaillardin and colleagues (2012, FEMS Yeast Research 12:317) used code 4 for five *Yarrowia*-clade species. They also overrode GenBank's code 3 for others, including *Debaryomyces hansenii*.
- Wolters and colleagues (2023, Frontiers in Microbiology, PMC10701893) compared 353 yeast mitochondrial genomes and assigned a code table to each.
- GenBank has begun fixing records, as shown above.

What we add is the list of records that still carry the wrong table, the size of the error in each, its spread into UniProt and AlphaFold DB, corrected sequences, and the protein-level test. We found no earlier list or protein-level test of this kind, but our search was not exhaustive.

## Separate problem: 13 nuclear genes labelled mitochondrial

Twelve *P. kudriavzevii* records (MF740748 to MF740759) are labelled mitochondrial and translated with table 3. Their sequences lie on that yeast's nuclear chromosomes (CP028774 to CP028777), so they need table 1 and a corrected label, not table 4. Five of them end in TGA, a stop in table 1 that table 3 read as tryptophan. A *Metschnikowia bicuspidata* COX6A record (OQ999353) looks like the same mistake. That one rests on the gene being nuclear in other yeasts and was not checked against a genome. These 13 are not in the totals above.

## Limits

- The GenBank screen covered yeasts (Saccharomycotina) outside Saccharomycetaceae. Other groups were screened only in RefSeq.
- For 22 of the 533 records, the record's own genes don't settle the question, and 20 of those have no usable conserved position at all. They rest on taxonomy and on other records of the same species.
- *Hansenula sydowiorum* (EF599400) and *[Candida]* sp. CBS 2607 (HE575434, HE575457) go against NCBI Taxonomy on only a handful of positions each.
- "240 named organisms" counts names. A few are unnamed ("sp.") or varieties.
- 16 more records disagree with NCBI Taxonomy, but the genes could not settle them. They are listed separately and not counted.
- The corrected proteins change the genetic code only. Gene boundaries and introns are kept as annotated. Some annotated genes begin at ATA, which may be the wrong start, so the first residues of those proteins need care.
- The peptide search engine and raw-file reader were written for this project. They have not been compared with standard software.

## Files

- `data/records_to_correct.tsv`: every record, both codes, the evidence and the number of wrong residues
- `data/corrected_proteins.faa`: 3,355 corrected proteins (the red alga's GenBank copy, OR885327, matches its RefSeq record and is not repeated)
- `data/uniprot_entries_to_correct.tsv`: the 355 UniProt entries and each residue that changes
- `data/protein_evidence_*.tsv`: every accepted peptide, with its score
- `data/nuclear_genes_labelled_mitochondrial.tsv` and `data/uniprot_entries_nuclear_genes.tsv`: the separate problem
- `data/records_not_judged.tsv`: the 16 undecided records

Protein data: PXD048342 (doi 10.1038/s41564-025-02189-z), PXD048012 (doi 10.1038/s41589-024-01571-y), PXD033522 (doi 10.1126/sciadv.add3855), PXD058585 (doi 10.1021/acs.jproteome.5c01273).

## Also found: three altered-looking records

In 17,956 records tested, three stand far apart because tryptophan positions carry a codon for another amino acid, while close relatives have TGA there.

| Record | Species | Conserved tryptophan positions | Changed to | Same positions in a close relative |
|---|---|---|---|---|
| NC_061212 (MZ853144) | *Leptobotia hengyangensis*, a fish | 41 | TGT at 37 | TGA at 38 (*L. rubrilabris*) |
| NC_039399 (MG951756) | *Linguatula serrata*, tongue worm | 37 | TGT at 24 | TGA at 34 (*Armillifer grandis*) |
| NC_033967 (KX529654) | *Ninox strenua*, an owl | 39 | AGT at 32 | TGA at 36 (*N. scutulata*) |

The cause could be sequencing or assembly errors, nuclear copies of mitochondrial genes, or a processing step that treated TGA as a stop codon. We cannot tell from the records. The owl was already flagged in 2021 (PMC8462277). The authors of the other two could check their raw reads.
