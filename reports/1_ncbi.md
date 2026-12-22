**Sent:** 22 December 2026, by email. The sent copy listed the RefSeq accessions without species names; the content is otherwise the same.
**To:** gb-admin@ncbi.nlm.nih.gov
**Subject:** 59 RefSeq mitochondrial genomes still use genetic code 3 instead of 4 (7 already fixed in GenBank)

Hi,

59 RefSeq mitochondrial records (58 yeasts and one red alga) are annotated with /transl_table=3, but they should use table 4. That puts wrong amino acids in 1,003 of their 1,010 proteins, about 9% of residues. Candidozyma auris (NC_053321) is one of them.

For 7 of them, the GenBank original was already changed to table 4 on 15-APR-2025, but the RefSeq copy wasn't. An example is NC_050338 (table 3) and MT442054 (table 4). The DNA is the same.

I'm not a biologist. The analysis and this note were done by Claude, an AI model, at my request, so please check it before acting on it.

Other evidence for table 4:

1. NCBI Taxonomy already lists mitochondrial code 4 for 56 of the 59.
2. At conserved positions in these records, ATA falls on Met 110 times, Ile 1,499 times and Leu 1,072 times. CTN falls on Leu 1,229 times and Thr 5 times.
3. Public mass-spectrometry data for C. auris (PXD048342) shows Ile/Leu at ATA in 14 of 14 peptides and Leu at CTN in 2 of 2. The same method gives Met and Thr in S. cerevisiae, where table 3 is right.

Four things that may need fixing:

- The 59 RefSeq records listed below.
- 474 GenBank records with the same problem. I understand those belong to their submitters. The full list is here: https://github.com/yoitsblang/genome-hunt/blob/main/data/records_to_correct.tsv
- Taxonomy entries that look wrong: Bostrychia tenuissima (taxid 196631) and Saccharomycopsis fibuligera (taxid 4944) list code 3, and Lodderomyces jiufengensis (taxid 497108) lists code 1.
- A different problem: 12 Pichia kudriavzevii records, MF740748 to MF740759, are labelled mitochondrial, but their sequences are on the nuclear chromosomes (CP028774 to CP028777). They should use table 1.

Everything is at https://github.com/yoitsblang/genome-hunt, including the corrected proteins.

Thanks,
Brandon Lang

RefSeq records whose GenBank original is already table 4:

NC_050343 (MT442067) Metschnikowia agaves
NC_050344 (MT442069) Metschnikowia cerradonensis
NC_050341 (MT442060) Metschnikowia continentalis
NC_050342 (MT442062) Metschnikowia dekortorum
NC_050338 (MT442054) Metschnikowia drakensbergensis
NC_050340 (MT442058) Metschnikowia hawaiiensis
NC_050339 (MT442056) Metschnikowia proteae

RefSeq records whose GenBank original is also still table 3:

NC_085549 (OR885327) Bostrychia tenuissima
NC_053321 (MT849287) Candidozyma auris
NC_010166 (DQ508940) Debaryomyces hansenii
NC_036103 (MF163266) Debaryomyces psychrophilus
NC_063703 (OW297541) Dujonia railenensis
NC_025768 (HG530139) Geotrichum candidum
NC_022434 (KF214631) Insectozyma bohioensis
NC_022435 (KF214632) Insectozyma prachuapensis
NC_067076 (OK589855) Insectozyma verbasci
NC_014693 (GU136397) Lodderomyces jiufengensis
NC_024095 (KJ459952) Magnusiomyces capitatus
NC_060461 (MK373800) Magnusiomyces fungicola
NC_024093 (KJ459950) Magnusiomyces ingens
NC_058229 (MK456489) Magnusiomyces paraingens
NC_058213 (MK373801) Magnusiomyces suaveolens
NC_024094 (KJ459951) Magnusiomyces tetraspermus
NC_050377 (MT433105) Metschnikowia aberdeeniae
NC_050838 (MT421952) Metschnikowia amazonensis
NC_050304 (MT449701) Metschnikowia arizonensis
NC_057617 (MW147605) Metschnikowia bicuspidata
NC_050376 (MT433103) Metschnikowia borealis
NC_050844 (MT444157) Metschnikowia bowlesiae
NC_050841 (MT421957) Metschnikowia caudata
NC_050302 (MT449698) Metschnikowia colocasiae
NC_050305 (MT449703) Metschnikowia cubensis
NC_050840 (MT421955) Metschnikowia drosophilae
NC_050301 (MT449696) Metschnikowia hamakuensis
NC_050843 (MT421961) Metschnikowia hawaiiana
NC_050846 (MT447079) Metschnikowia hibisci
NC_050172 (MT433119) Metschnikowia kamakouana
NC_050837 (MT421951) Metschnikowia kipukae
NC_050374 (MT433100) Metschnikowia lochheadii
NC_050382 (MT433115) Metschnikowia matae
NC_050381 (MT433114) Metschnikowia matae var. maris
NC_050303 (MT449699) Metschnikowia mauinuiana
NC_050842 (MT421959) Metschnikowia orientalis
NC_050379 (MT433109) Metschnikowia santaceciliae
NC_050378 (MT433107) Metschnikowia shivogae
NC_050845 (MT447075) Metschnikowia similis
NC_050375 (MT433102) Metschnikowia sp. 13-106.1
NC_050839 (MT421954) Metschnikowia torresii
NC_013255 (FN356025) Millerozyma farinosa
NC_014805 (HQ616673) Ogataea polymorpha
NC_084443 (OR664026) Saccharomycopsis fibuligera
NC_005972 (AY445918) Starmerella bacillaris
NC_031346 (CP014499) Sugiyamaella lignohabitans
NC_032030 (LT635763) Sungouiella intermedia
NC_016124 (FR877633) Yarrowia alimentaria
NC_016130 (FR877635) Yarrowia deformans
NC_016116 (FR877636) Yarrowia galli
NC_016126 (FR877634) Yarrowia phangngaensis
NC_050380 (MT433111) [Candida] ipomoeae
