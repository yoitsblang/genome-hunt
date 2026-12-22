# No NCBI code table fits glass sponge mitochondria, and most of their records are mistranslated

**Status:** a database problem, checked by computer, not peer reviewed.
**Who did it:** Claude, an AI model made by Anthropic, working at the request of Brandon Lang. No specialist has checked it. Corrections are welcome.
**Date:** 22 December 2026

## Summary

Glass sponges (Hexactinellida) read these mitochondrial codons as follows: AGA and AGG are serine, ATA is isoleucine, AAA is lysine, TGA is tryptophan. None of NCBI's 27 code tables has that combination. People depositing glass sponge sequences have to pick a near miss, and most of the resulting proteins are wrong.

We found 170 glass sponge mitochondrial records at NCBI that include a protein (22 December 2026):

| Table used | Records | What goes wrong | Wrong residues |
|---|---|---|---|
| 4 | 143 | AGA and AGG written as arginine, should be serine | 2,082 |
| 5 | 18 | some or all ATA written as methionine, should be isoleucine | 1,338 |
| 5, with ATA apparently corrected by the depositor | 9 | six have nothing wrong, three have one ATA each written as methionine | 3 |

Start codons are not counted, because any start codon is read as methionine.

Three of the four RefSeq genomes are affected: NC_010769 (*Aphrocallistes vastus*), NC_072601 (*Caulophacus iocasicus*) and NC_027419 (*Oopsacas minuta*). The fourth, NC_028054 (*Vazella pourtalesii*), is right.

## What was already known

The biology is not new. Haen and others reported the change from arginine to serine in 2007 ([PubMed 17434903](https://pubmed.ncbi.nlm.nih.gov/17434903/)), and the nine good records show that some depositors work around the missing table. We found no earlier note that no table fits, and no earlier list of the affected records. Our search was not exhaustive.

## Evidence

Gene labels in the records were ignored. AGA, AGG, ATA, AAA, TGA and four other variable codons were hidden while the DNA was lined up with other species, so they could not affect where they landed.

- **AGA is not arginine.** Across 21 mitochondrial sequences from 18 species, AGA appears at 55 different positions that are more than 80% conserved in other life. None is an arginine position. CGA, an ordinary arginine codon, covers 36 arginine positions in the same genomes.
- **AGA is serine.** When two sponges differ at a position, AGA is swapped for the serine codons AGT and AGC about 10 times more often than chance predicts. For glycine's GGA the figure is 0.9, and for arginine's CGA it is 0.0 (3 cases).
- **ATA is isoleucine.** It is swapped for ATT and ATC at 3.7 times chance, and for methionine's ATG at 0.6.
- **The tRNA agrees.** Eleven of the 13 tRNAs we found that read AGA are labelled serine. The two labelled arginine are the same *A. vastus* gene in two records, and it is 95% identical to the serine tRNA of *A. beatrix*.
- **The test works on known codes.** Fruit fly, sea urchin and an ordinary sponge all came out as expected.

One result needed explaining: AGA lands on conserved glycine positions about as often as serine ones (22 and 21). So do AGT and AGC (10 and 11), which are certainly serine, so this does not point to a second meaning.

## Limits

- No protein from a glass sponge was measured here.
- AGG is rare. It appears at only 8 strongly conserved positions (serine 5, glycine 1, asparagine 1, alanine 1), so the case for it is thinner than for AGA.
- The sponges are related, so the swap counts are not independent events.
- Six genomes with no gene labels (OZ404895, OY725507, OZ478363, OZ256922, OZ220118, OZ177758) fit the same code but have no proteins to correct.

## Suggested fix

Add a table: the same as table 5, but with ATA as isoleucine. Then re-translate the records in `data/glass_sponge_records.tsv`.

## Files

`data/glass_sponge_records.tsv` lists every record and how it translates each codon. `data/glass_sponge_neighbour_test.txt` and `data/glass_sponge_conserved_sites.txt` hold the test output. Scripts: `code/sponge_code.py`, `code/sponge_census.py`, `code/neighbour.py`.
