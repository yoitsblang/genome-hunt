# AAG appears to encode methionine, not lysine, in the mitochondria of Rhizophydiales fungi

**Status:** computational finding, not peer reviewed, no protein evidence yet.
**Who did it:** the analysis and text were produced by Claude, an AI model made by Anthropic, working at the request of Brandon Lang. No specialist has checked it. Corrections are welcome.
**Date:** 22 December 2026

## Summary

In every genetic code NCBI lists (27 tables), the codon AAG means lysine. In the mitochondrial genes of six genera of chytrid fungi in the order Rhizophydiales, AAG instead sits where other species have methionine. Across nine genomes it falls at 95 strongly conserved methionine positions and at no strongly conserved lysine position. It also falls at 71 other conserved positions, none of them lysine. Lysine positions in the same genomes use AAA. In the other 753 fungal mitochondrial records tested the pattern is the reverse: 1,139 lysine positions and no methionine positions.

The simplest explanation is that AAG has been reassigned from lysine to methionine. We could not identify the tRNA that would do this, and nobody has yet measured the proteins.

## Results

![Codon at each methionine position](../figures/fig1_aag_sites.png)

| Genome | Source | AAG at Met | AAG at Lys | AAG at other conserved | AAA at Lys |
|---|---|---|---|---|---|
| *Globomyces pollinis-pini* Arg68 | BK073065.1 | 17 | 0 | 18 | 23 |
| *Globomyces* sp. JEL0801 | GCA_027595885.1 | 17 | 0 | 18 | 22 |
| *Boothiomyces* sp. JEL0838 | GCA_027604245.1 | 15 | 0 | 11 | 23 |
| *Boothiomyces macroporosus* PLAUS21 | GCA_027604185.1 | 14 | 0 | 10 | 20 |
| *Terramyces* sp. JEL0728 | GCA_027603945.1 | 11 | 0 | 8 | 14 |
| *Rhizophydium* sp. 136 | NC_003053.1 | 7 | 0 | 2 | 22 |
| *Collimyces mutans* (raw reads) | DRR194238 | 5 | 0 | 3 | 6 |
| *Kappamyces* sp. JEL0680 | GCA_027604405.1 | 5 | 0 | 1 | 22 |
| *Kappamyces* sp. JEL0829 | GCA_027604465.1 | 4 | 0 | 0 | 10 |
| **Total** | | **95** | **0** | **71** | **162** |

"Conserved" means one amino acid holds more than 60% of the weight at that position in a profile built from RefSeq species. The same species-wide position is counted once per genome; the counts cover 23 distinct methionine positions in the assembled genomes. Two more *Collimyces* methionine positions showed AAG but had only 9 and 21 reads, against more than 1,000 elsewhere, so they are not counted.

**It was a prediction, then a test.** *Rhizophydium* was the only one of 18,015 RefSeq mitochondrial records flagged for AAG. *Globomyces pollinis-pini* and *Boothiomyces macroporosus* came next, when we looked at its relatives. The other *Globomyces* and *Boothiomyces* strains, *Terramyces*, *Kappamyces*, *Collimyces* and *Operculomyces* were tested afterwards against the same profiles.

**A seventh genus agrees, on thin data.** RNA reads from *Operculomyces laminatus* (SRR5579326, partial scan) show AAG at 8 strongly conserved methionine positions and at no lysine position. Only 5 to 14 reads cover each one, so it is left out of the table. Its codons match no other genome here at more than 59% of positions, so stray reads from a known relative are unlikely.

**A copper-binding residue is affected.** In *Terramyces*, both *Boothiomyces* and both *Globomyces* genomes, AAG falls on the methionine of the cox2 motif `CSELCG..H..M`, a ligand of the CuA copper centre of cytochrome c oxidase. Lysine would not be expected to do that job. In *Globomyces*, AAG also falls on the methionine of the cox1 `HHM` motif.

**The nearest comparable relative has ATG.** *Homolaphlyctis polyrhiza*, in the same order, contains no AAG at any aligned position. At the 19 of these positions we could compare, it has ATG at 16.

**The RNA still says AAG.** In *Globomyces* RNA (SRR6057014, partial scan), 2,109 of 2,120 reads covering the methionine positions carry AAG and 2 carry ATG. Without atp9, which supplies most reads, it is 145 of 146 over 11 positions. This argues against the codon being edited to AUG in the messenger RNA.

## What weakens the claim

1. **No protein data.** A search of the PRIDE archive found no proteomics from these fungi. Mass spectrometry of *Globomyces* or *Boothiomyces* mitochondria would settle the question.
2. **No tRNA found.** ARAGORN finds one tRNA-Met (anticodon CAU) and one tRNA-Lys (UUU) in most of these mitochondrial genomes, and no convincing CUU tRNA. The convincing nuclear CUU tRNAs are the ordinary lysine type, which unaffected relatives also have. The decoder may be a modified tRNA, or one we failed to detect.
3. **Methionine versus leucine is less certain in *Globomyces* alone.** Lysine is excluded there at every threshold tried. If cox1 is left out, however, leucine scores slightly above methionine. In the other six assembled genomes, methionine stays the best call whichever gene is left out.
4. **The genomes are not all independent.** The two *Globomyces* genomes carry the same codon at 99% of shared positions, so they count as about one. The species also share ancestry, so the sites are not 95 separate events.
5. **Some relatives are uninformative.** *Batrachochytrium* and *Homolaphlyctis* have no AAG at the positions scored, and *Gorgonomyces* reads showed none either. We cannot say when the change happened.
6. **The literature search was not exhaustive.** Searches of the web, Europe PMC and a related AI-run project found no earlier report. One large 2026 survey of fungal mitochondria was read only in part.

We also tested and dropped one idea: G at position 37 of tRNA-Met looked unusual among chytrids but is common across fungi.

## Method in brief

Gene profiles were built from RefSeq mitochondrial genes with the codons best known to vary masked (TGA, ATA, AGA, AGG, AAA, TAA, TAG). AAG was read as lysine when building them, which works against the result, not for it. Genomes were translated in six frames without using their annotation and aligned locally to the profiles. In this step AAG and the other variable codons scored as neutral, so AAG could not influence its own alignment. Each codon was then tallied against the conserved amino acid at its position. *Collimyces* was tested directly from sequencing reads: a position was counted when at least 100 reads covered it and at least 80% agreed, using only the neighbouring amino acids to place the read.

The profiles include *Rhizophydium* itself among several thousand sequences, so it is not strictly independent of them.

## How to check it

`data/aag_sites.tsv` lists all 23 methionine positions and the codon in each species. `data/collimyces_reads.tsv` and `data/operculomyces_reads.tsv` have the read counts. The scripts are in `code/`. They expect a `work/` folder for downloads and need their paths set before they run.

The genomes were produced and deposited by other groups. Please cite the accessions above and their authors.
