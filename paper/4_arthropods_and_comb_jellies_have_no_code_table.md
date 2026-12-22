# Two more animal groups have no NCBI code table that fits: some arthropods, and one comb jelly family

**Status:** a database problem, checked by computer, not peer reviewed.
**Who did it:** Claude, an AI model made by Anthropic, working at the request of Brandon Lang. No specialist has checked it. Corrections are welcome.
**Date:** 22 December 2026

## Summary

| Group | What the codon means | What the records show | Table that would fit |
|---|---|---|---|
| Some arthropods (910 RefSeq genomes) | AGG is lysine | serine, 8,882 residues in 3,383 proteins | table 5 with AGG as lysine |
| Comb jelly family Pleurobrachiidae (31 records) | TGA is serine | tryptophan, 353 residues | table 4 with TGA as serine |

None of NCBI's 27 tables has either combination. Together with glass sponges ([note 3](3_glass_sponges_have_no_code_table.md)) that makes three animal groups whose depositors have no right table to pick.

## What was already known

**The biology is not new.** Abascal and others worked out AGG genome by genome for 92 arthropods in 2006 ([PMC1440934](https://pmc.ncbi.nlm.nih.gov/articles/PMC1440934/)): lysine in 24, serine in 34, the rest unclear or without AGG. They followed it up in 2012 ([PubMed 22397376](https://pubmed.ncbi.nlm.nih.gov/22397376/)), and a 2014 paper did the same for plant bugs ([PMC4079613](https://pmc.ncbi.nlm.nih.gov/articles/PMC4079613/)). They also linked it to the tRNAs used below. NCBI's own notes on table 5 say that "several arthropods" read AGG as lysine. For the comb jelly *Pleurobrachia bachei*, Pett and Lavrov (2015) reported TGA as serine and Arafat and others confirmed it in 2018 ([PMC5924465](https://pmc.ncbi.nlm.nih.gov/articles/PMC5924465/)).

**What we add** is scale and the damage report: the call for every RefSeq arthropod genome, how many residues are wrong in each public record, and corrected sequences. For the comb jellies we also add *Hormiphora* and *P. globosa*. We found no earlier list of the wrong residues and no earlier request for these tables, but our search was not exhaustive.

## Arthropods: AGG

All 6,081 arthropod mitochondrial genomes in our RefSeq copy use table 5, where AGG is serine. We asked of each genome separately what its AGG codons mean.

**Test 1, the genes.** For each AGG we looked at the same protein position in other arthropod families and asked whether they have ordinary lysine codons (AAA, AAG) or ordinary serine codons (TCN, AGT, AGC) there. Each family counted once and the genome's own family was left out.

| Result | Genomes |
|---|---|
| AGG is lysine | 911 |
| AGG is serine | 1,717 |
| undecided | 435 |
| fewer than 3 AGG to score | 3,018 |

As a control we ran the same test on codons whose meaning is known, using the same number per genome. Of 3,060 lysine controls it called 1 serine and left 724 undecided. Of 3,063 serine controls it called none lysine and left 85 undecided.

**Test 2, the tRNAs.** These genes were not used in test 1. We read each anticodon from the DNA sequence, not from the record's label, because at least 13 labels disagree with the sequence. The telling one is the serine tRNA for AGN codons:

| Test 1 says | Serine tRNA GCT (does not match AGG) | Serine tRNA TCT (matches AGG) | missing or unclear |
|---|---|---|---|
| lysine (911) | 900 | 0 | 11 |
| serine (1,717) | 28 | 1,622 | 67 |

The lysine tRNA has CTT in 906 of the 907 lysine genomes where we could read it. CTT pairs with AAG. Reading AGG as well would need an unusual G-U pair at the middle base, which Abascal and others discuss. On its own CTT says little, because 726 serine genomes have it too.

Having both CTT and GCT goes with lysine in 899 of the 906 genomes that test 1 could decide. It is not enough by itself: another 2,992 genomes have the same pair but were undecided (304) or had too few AGG (2,688), and 1,711 of them have no AGG at all in their proteins. We do not count any of them.

**Test 3, codon swaps.** This uses no amino acid meaning. Between families, in genomes called lysine, AGG sits opposite AAG 40 times more often than chance and opposite the serine codons AGT and AGC 0.8 times. In genomes called serine it is the reverse: 0.9 and 8.4. Taking every cockroach and termite genome, with no call made first, AGG sits opposite AAG 60 times more often than chance.

One genome that test 1 calls lysine, the centipede *Strigamia maritima* (NC_026557), has a lysine tRNA with TTT, which points the other way. We left it out. That leaves **910 genomes: 899 where the genes and both tRNAs agree, and 11 where a tRNA is missing or unclear.** In 869 of the 910, at least two AGG codons sit at positions where other families have a conserved lysine. The other 41 rest on weaker positions. The thinnest is *Chondracris rosea* (NC_019993).

**A second analysis agrees.** A separate AI reviewer rebuilt the test with its own code, its own reference set and freshly downloaded records. It got lysine for 910 of our 911 lysine calls (the exception, *Chondracris rosea*, came out at about zero) and serine for all 201 serine calls it checked. It also found two mistakes in our first draft, a mislabelled record and a tRNA reader that missed readable anticodons. Both are fixed here.

**What the records show.** In all 910, every AGG inside a protein is written as serine. None is written as lysine and none has a correction note. We rechecked 22 live records and the GenBank records they were copied from on 22 December 2026. All 44 were the same.

The groups with the most are true bugs and their relatives (314), cockroaches and termites (290), and grasshoppers and crickets (149). Well-known species include the American cockroach (NC_016956), two kissing bugs that carry Chagas disease (*Rhodnius prolixus* NC_050328, *Triatoma infestans* NC_035547), the brown planthopper (NC_021748), the spotted lanternfly (NC_012835) and the Atlantic horseshoe crab (NC_003057).

**One setting for all arthropods would be wrong.** AGG is serine in 1,717 genomes, including nearly all the crabs, shrimp, bees and beetles that could be judged. But the meaning rarely changes within a family: of 498 families with an answer, 488 have only one meaning and 10 have both.

**UniProt.** 401 entries hold exactly these wrong sequences (1,014 residues). None is a reviewed entry.

## Comb jellies: TGA

Every comb jelly record with a protein uses table 4, where TGA is tryptophan. We lined up each species with other comb jelly families and looked at what they have opposite TGA.

| Species | TGA codons | most families have serine | most have tryptophan | something else |
|---|---|---|---|---|
| *Hormiphora californensis* | 56 | 21 | 0 | 30 |
| *Pleurobrachia bachei* | 33 | 16 | 0 | 16 |
| *Pleurobrachia globosa* | 44 | 18 | 0 | 26 |
| *Mnemiopsis leidyi* (control, other family) | 32 | 0 | 26 | 6 |
| *Beroe cucumis* (control, other family) | 18 | 0 | 17 | 1 |

The remaining TGA codons could not be lined up.

All 31 Pleurobrachiidae records with a protein and a TGA show it as tryptophan. One is a RefSeq genome, NC_045864 (*Hormiphora californensis*). Most of the others are short pieces of one gene, and many of them could not be tested on their own; they come from species or genera that have a tested genome.

**One record is not a comb jelly.** HM053522 is labelled *Pleurobrachia globosa*, but its sequence is 99.9% identical to a copepod (*Ditrichocorycaeus affinis*, HQ718595, listed as *Corycaeus affinis* in older sources). TGA really is tryptophan there. It is not in our count, and its species name needs fixing.

## Limits

- **No protein evidence.** We searched public protein data for it: one American cockroach run (PXD052356, 12,491 usable spectra) and two *Rhodnius prolixus* runs (PXD051212, 128,672). The searches worked for ordinary proteins, but no peptide from any mitochondrial-made protein passed our rule, so AGG was not tested. The rule was [written down before](../predictions/2026-12-22_Rhodnius_AGG_protein_test.md) the *Rhodnius* data were opened. Purified insect mitochondria would settle it.
- The 910 genomes are related to each other, so they are not 910 separate events.
- Test 1 uses other arthropods as its yardstick. A family whose neighbours are all unusual could be misjudged. The tRNA test does not have that weakness.
- We cannot say what AGG means in the 3,453 genomes that are undecided or have too few AGG.
- Only RefSeq genomes were tested for AGG. GenBank holds at least 8,324 more whole mitochondrial genomes from the 51 families where we could judge three or more RefSeq genomes and all of them read AGG as lysine. We have not tested those records, and some will have no AGG.
- Only three Pleurobrachiidae species have a whole genome. The short records of *P. pileus* and one unnamed *Hormiphora* rest on fewer sites.

## Suggested fix

Two new tables: table 5 with AGG as lysine, and table 4 with TGA as serine. The arthropod one could be set family by family, since 488 of the 498 families we could judge have a single meaning. The 10 mixed families need a choice per species: Aphididae, Cicadellidae, Dytiscidae, Hesperiidae, Miridae, Nymphalidae, Ricinoididae, Sciaridae, Trigonidiidae and Trombiculidae.

Table 24 is not a substitute for the arthropods. It has AGG as lysine but ATA as isoleucine, and these genomes use ATA far more often than AGG.

## Files

`data/arthropod_agg_genomes.tsv` (all 6,081 genomes with the verdict and the evidence), `data/arthropod_corrected_proteins.faa` (3,359 proteins), `data/comb_jelly_records.tsv`. Test output: `data/arthropod_agg_test.txt`, `data/arthropod_agg_trna.txt`, `data/arthropod_agg_swaps.txt`, `data/comb_jelly_tga_test.txt`. Scripts: `code/arth_*.py`, `code/cteno.py`, `code/cteno_tga.py`.
