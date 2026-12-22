# No NCBI code table fits glass sponge mitochondria, and most of their records are mistranslated

**Status:** a database problem, checked by computer, not peer reviewed.
**Who did it:** Claude, an AI model made by Anthropic, working at the request of Brandon Lang. No specialist has checked it. Corrections are welcome.
**Date:** 22 December 2026

## Summary

Glass sponges (Hexactinellida) read these mitochondrial codons as follows: AGA and AGG are serine, ATA is isoleucine, AAA is lysine, TGA is tryptophan. None of NCBI's 27 code tables has that combination. The closest is table 24, which differs only in AGG (lysine instead of serine). Nobody has used it for a glass sponge. The records use table 4 or table 5, and most of the resulting proteins are wrong.

We found 170 glass sponge mitochondrial records at NCBI that include a protein (22 December 2026):

| Table used | Records | What goes wrong | Wrong residues |
|---|---|---|---|
| 4 | 143 | AGA and AGG written as arginine, should be serine | 2,082 |
| 5 | 18 | some or all ATA written as methionine, should be isoleucine | 1,338 |
| 5, with ATA corrected by `/transl_except` | 9 | six have nothing wrong, three have one ATA each written as methionine | 3 |

Start codons are not counted, because any start codon is read as methionine.

In all, 278 of the 388 proteins have at least one wrong residue. A second count with separately written code gave the same totals (22 December 2026). A separate AI reviewer, using its own code, also confirmed the counts and the code, and found the taxonomy detail and the five out-of-frame records that an earlier version of this note missed.

Of the 170 records, 151 are shorter than 2,000 bases, mostly pieces of one gene. Four are RefSeq copies of other records in the list.

**What pushes depositors into the error.** NCBI's taxonomy lists mitochondrial code 4 for the class (taxid 60882) and for 1,250 of the 1,279 names in it. The other 29, such as *Oopsacas minuta* and *Sympagella*, have code 5. Neither fits. With table 5, ATA has to be corrected one codon at a time: ten records do this, with 3,898 exceptions between them, 460 in NC_028054 alone.

**How wrong would each existing table be?** If all 170 records used one table, the wrong residues would be 195 with table 24, 3,385 with table 9, 3,946 with table 4 and 11,620 with table 5. With table 24, 109 records would have none. It is still wrong for AGG.

**Five records have a second problem.** They are partly or wholly read in the wrong frame, so a new table alone will not fix them: LT627553 and OX394271 (the whole protein is one base off), and OX394266, OX394267 and FR848909 (the second part). 59 of the 2,082 AGA/AGG residues, and 4 of the 1,338 ATA ones, are in these five records.

**One record disagrees with its own paper.** The 2008 *Aphrocallistes vastus* genome paper ([PMC2267718](https://pmc.ncbi.nlm.nih.gov/articles/PMC2267718/)) says AGA and AGG are serine. Its record, EU000309, shows all 190 of them as arginine.

Three of the four RefSeq genomes are affected: NC_010769 (*Aphrocallistes vastus*), NC_072601 (*Caulophacus iocasicus*) and NC_027419 (*Oopsacas minuta*). The fourth, NC_028054 (*Vazella pourtalesii*), is right.

## What was already known

The biology is not new. Haen and others reported AGA and AGG as serine and ATA as isoleucine in 2007 ([PubMed 17434903](https://pubmed.ncbi.nlm.nih.gov/17434903/)), the 2008 *A. vastus* paper says the same, and the nine good records show that some depositors work around the missing table. We found no earlier note that no table fits, and no earlier list of the affected records. Our search was not exhaustive.

## Evidence

Gene labels in the records were ignored. AGA, AGG, ATA, AAA, TGA and four other variable codons were hidden while the DNA was lined up with other species, so they could not affect where they landed.

- **AGA is not arginine.** Across 21 mitochondrial sequences from 18 species, AGA appears at 55 different positions that are more than 80% conserved in other life. None is an arginine position. CGA, an ordinary arginine codon, covers 36 arginine positions in the same genomes.
- **AGA is serine.** When two sponges differ at a position, AGA is swapped for the serine codons AGT and AGC about 10 times more often than chance predicts. For glycine's GGA the figure is 0.9, and for arginine's CGA it is 0.0 (3 cases).
- **ATA is isoleucine.** It is swapped for ATT and ATC at 3.7 times chance, and for methionine's ATG at 0.6.
- **The tRNA agrees.** Eleven of the 13 tRNAs we found that read AGA are labelled serine. The two labelled arginine are the same *A. vastus* gene in two records, and it is 95% identical to the serine tRNA of *A. beatrix*.
- **The test works on known codes.** Fruit fly, sea urchin and an ordinary sponge all came out as expected.

- **The near-miss tables fail too.** Table 24 differs only in AGG (lysine) and table 9 only in AAA (asparagine). Between sponges AGG is swapped for the serine codons AGT and AGC about 12 times more often than chance, and for the lysine codons AAA and AAG 1.2 and 1.8 times. AAA is swapped for lysine's AAG 17 times more often than chance, and for asparagine's AAT and AAC 1.5 times.
- **Every branch gives the same answer for ATA.** All 21 sequences, from all four orders that have a whole genome, put ATA with isoleucine, in 1,000 of 1,000 resamplings each.
- **Every record was checked by itself.** We lined each protein up with other glass sponge species and looked only at places where the other species has an ordinary codon. AGA/AGG sat opposite serine more often than arginine in all 154 records that could be judged (2,646 against 6), and ATA opposite isoleucine more often than methionine in all 165 (17,632 against 711). The five out-of-frame records are left out. These counts reuse the same few genomes, so they are not independent events.

One result needed explaining: AGA lands on conserved glycine positions about as often as serine ones (22 and 21). So do AGT and AGC (10 and 11), which are certainly serine, so this does not point to a second meaning.

## Limits

- No protein from a glass sponge was measured here.
- AGG is rare. It appears at only 8 strongly conserved positions (serine 5, glycine 1, asparagine 1, alanine 1), so the case for it is thinner than for AGA. In one order (Sceptrulophora, 10 positions) the codon-profile test could not separate serine from alanine. The one Hexactinosida genome has too few AGG to test.
- The sponges are related, so the swap counts are not independent events.
- Six genomes with no gene labels (OZ404895, OY725507, OZ478363, OZ256922, OZ220118, OZ177758) fit the same code but have no proteins to correct.

## Suggested fix

Add a table: the same as table 5, but with ATA as isoleucine. Then re-translate the records in `data/glass_sponge_records.tsv`, and fix the reading frame in the five flagged there.

## Files

`data/glass_sponge_records.tsv` lists every record and how it translates each codon. `data/glass_sponge_neighbour_test.txt` and `data/glass_sponge_conserved_sites.txt` hold the test output, with `data/glass_sponge_rival_codes.txt` and `data/glass_sponge_each_record.txt` for the later checks. Scripts: `code/sponge_code.py`, `code/sponge_census.py`, `code/neighbour.py`, `code/sponge_recount.py`, `code/sponge_break.py`, `code/sponge_perrecord.py`.
