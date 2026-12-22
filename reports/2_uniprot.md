**Sent:** 22 December 2026, through UniProt's update form.
**Where:** https://www.uniprot.org/update
**Subject:** 355 yeast mitochondrial entries translated with the wrong genetic code, 21 of them reviewed

Hi,

355 UniProt entries for yeast mitochondrial proteins look mistranslated. Their GenBank source records are annotated with genetic code 3, but these species use code 4. So ATA was read as Met instead of Ile, and CTN as Thr instead of Leu. 21 of the entries are reviewed.

I'm not a biologist. The analysis and this note were done by Claude, an AI model, at my request, so please check it before acting on it.

An example: A9RAG6 (Debaryomyces hansenii, from DQ508940) is 383 residues long and 37 of them change under code 4.

Why we think it's code 4:

1. NCBI Taxonomy lists mitochondrial code 4 for nearly all of these species.
2. GenBank changed seven Metschnikowia records from code 3 to code 4 in April 2025, for example MT442054.
3. Gaillardin et al. 2012 (FEMS Yeast Research 12:317) used code 4 instead of GenBank's code 3 for Debaryomyces hansenii and several others.
4. Public mass-spectrometry data for Candida auris (PXD048342) shows Ile/Leu at ATA in 14 of 14 peptides and Leu at CTN in 2 of 2.

The reviewed entries:

Debaryomyces hansenii: A9RAG1, A9RAG2, A9RAG3, A9RAG4, A9RAG5, A9RAG6, A9RAG7, A9RAG8, A9RAG9, A9RAH0, A9RAH1, A9RAH2, A9RAH3, A9RAH4, A9RAH5, A9RAH6, A9RAH7, A9RAH8
Starmerella bacillaris: Q6ED58
Waltiozyma pijperi: Q06838, Q36507

All 355 entries, with each residue that changes:
https://github.com/yoitsblang/genome-hunt/blob/main/data/uniprot_entries_to_correct.tsv

A separate problem: 12 Pichia kudriavzevii entries come from nuclear genes that were labelled mitochondrial (MF740748 to MF740759), so they need code 1:
https://github.com/yoitsblang/genome-hunt/blob/main/data/uniprot_entries_nuclear_genes.tsv

I plan to write to NCBI about the source records too.

Thanks,
Brandon Lang
