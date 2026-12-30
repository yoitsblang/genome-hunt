# CHIMERA: reference chloroplast genomes that are stitched from two plants
Written 29 Dec 2026, 13:53, before any window comparison was run.

Question: the official reference collection (NCBI RefSeq, plastid release on disk since 22 Dec 2026) is used to name plants from their DNA. Are there genomes in it whose one half belongs to one plant and whose other half to another?
Known before: bacterial pieces in three plastid genomes (Robinson et al. 2022, https://pmc.ncbi.nlm.nih.gov/articles/PMC8793683); outliers, mostly wrong names, in a pan-genome study (https://arxiv.org/pdf/2504.20034). No study of stitched ones found on 29 Dec 2026 (two searches; that is not proof).

Method, fixed now:
1. Cut every genome into windows of 5,000 letters. For each window keep a sketch (smallest hashes of 21-letter words, both strands).
2. For each window find the genomes of OTHER species that share most hashes.
3. A genome is a candidate when at least 3 windows in a row fit family (or genus) A clearly better than its own label's group, and at least 3 other windows in a row fit group B, where A and B are not each other's closest relatives in the rest of the collection.
4. Wrong name = nearly all windows fit another genus or family than the label. Listed apart.
Controls: (a) 200 artificial chimeras made from two real genomes of different genera and of different families: share found = sensitivity. (b) The three known bacterial cases must show up as windows with no plant relative. (c) 200 random normal genomes looked at by the same rule after shuffling nothing: false alarms are counted by hand check with real alignments.
5. Every candidate is checked by letter-by-letter alignment on both sides of the seam before it is called one. Natural causes to keep apart: true transfer between plants, hybrids with chloroplast capture (whole genome, no seam), copies in the inverted repeat.
Nobody is written to before Brandon has seen it, except NCBI if the case is certain (his order of 29 Dec: mail who needs to be mailed, one mail per find).

## 29 Dec 2026, 14:23: first pass
200 planted chimeras (parents taken out): 94 % (two genera of one family) and 99 % (two families) above a gain of 0.02. 15,209 real genomes: 208 above 0.02, 23 of them with two families, 6 above 0.05 with two families.
Letter check: NC_046827.1 Leucanthemum maximum holds 55.5-84 kb of Alcea rosea at 100.0 %; NC_084257.1 Utricularia aurea holds 15-27 kb of Arabidopsis at 99.9-100 %; NC_037903.1 Podophyllum peltatum has the inverted repeat of Quercus rubra; NC_069066.1 Roridula gorgonias has 120-128 kb of Grubbia tomentosa; NC_029962.1 Hanguana malayana and NC_041279.1 Limonium tenellum share 114-122 kb at 99.3 %.
Second scan, rule fixed now: a window (5,000 letters, at least 20 words) is FOREIGN when a genome of another family shares at least 85 % of its words and no genome of the own family (other than itself) shares more than that minus 25 points. A genome is WRONG NAME when genomes of another family (or genus) share at least 85 % of all words and the best of its own family (genus) at least 20 points less. Families with fewer than two genomes in the collection cannot be judged this way and are listed apart.

## 29 Dec 2026, 15:32: results
Letter check, donors, edges, other genomes of the same species, gene test, sensitivity: done.
STITCHED: 23 genomes (25 pieces, 536 to 29,424 letters, all from another plant family). Donor matches 99-100 % in 21, about 96 % in two (rose in Pedicularis oederi, Parnassia in Gentiana rubicunda). 18 of the 23 species have independent genomes, 55 in all: none has the piece. Carpinus tientaiensis KY174338.1 has it, but comes from the same department three days later, so it does not count. No second genome: Leucanthemum maximum (two sister species: 100 % outside, 78 % inside), Sigesbeckia, Euphrasia, Tripladenia.
Mayapple NC_037903.1: both inverted repeats are oak (about 89,000-109,500 and 134,000-155,000); the rest is true mayapple (99.9 % to PV192923.1).
WRONG PLANT: 51 records (29 other family, 22 other genus). 16 are in arXiv 2504.20034, Withania was left out as doubtful in PMC12234071. State on 29 Dec: NC_044864.1 corrected on 18 Dec 2026 by the owners; three replaced at the source but not in RefSeq (OP526391.2, OK649927.2, OR711909.2, checked: right plants now); NC_040204.1 wrong only in RefSeq; 46 unchanged.
Sensitivity (150 planted pieces each): 600 letters 63 %, 1,000 81 %, 2,000 83 %, 5,000 93 %, 10,000 97 %.
Changed after the first plan: the 5,000-letter windows were too coarse, so a finer scan (every 32nd word, own family against all others) was added; the 85 % rule was replaced by the letter check with 500-letter steps.
Mistakes found and mended: a count said 17 species with second genomes, it is 18; the mayapple comparison first read past the end of the file and compared the genome with itself.
Left aside: Tetraena simplex, Cressa cretica (weak); algae with shared pieces; about 30 changed genus names.

# STOWAWAYS: stray organelles in whole-genome projects
Written 29 Dec 2026, 15:45, before any of these sequences was compared (one case known: OZ123623.1, filed under Samolus valerandi in the Darwin Tree of Life, is walnut at 99.96 %; found by BLAST during CHIMERA).
Question: how many chloroplasts and animal mitochondria filed with whole-genome assemblies belong to another species than the genome?
Material: all NCBI records with "genome assembly" in the title, chloroplast 50,000 to 400,000 letters; animal mitochondria 9,000 to 40,000 letters.
Rule: compare each with all RefSeq plastid (or mitochondrial) genomes by shared 21-letter words, then letter by letter in 500-letter steps. STRAY = another family matches at 98 % or better AND the best genome of the named family is at least 3 points lower; for the same family: another genus at 99.5 % or better and the named genus, if in the collection, at least 2 points lower.
Before a case counts: (1) the named species or genus must be testable (own plastid, or matK/rbcL/COI records); (2) RefSeq genomes from the CHIMERA error list are not used as witnesses; (3) check whether the same assembly also holds the right organelle (then it is a stowaway) or not (then the genome itself must be tested: sample swap?).
Natural explanations to keep apart: parasites and their hosts, food, algae living in the species, hybrids with captured chloroplasts, renamed genera.
Literature: the project's own team finds passengers in raw data on purpose (MarkerScan, CobiontID). Not found on 29 Dec: a check of the filed organelle records.
First comparison 16:02: 2,946 chloroplasts. Candidates: Populus tremula LT727841/860/874 = Picea; Armoracia rusticana OZ278783 = Bryonia; Corylus avellana OZ335701 = Veronica; Salix phylicifolia OZ502541 = Solidago; Calendula arvensis OZ581601 = Erigeron; Chloris flagellifera OZ217166 = Dactyloctenium (name question?). To do: families for the genera that are not in RefSeq, letter check, does the assembly also hold the right chloroplast, and is the stray identical to another sample of the same project (carry-over in the laboratory)?

### STOWAWAYS, step 2 (29 Dec 2026, 16:10)
Every project chloroplast against every other one (self.py, selfpairs.json), then the pairs cut into 1,000-letter pieces (hd.py):
- willow OZ502541.1 = goldenrod OZ482166.1: 152 of 152 pieces letter for letter, both 152,877 long
- hazel OZ335701.1 = slender speedwell OZ498989.1: 150 of 150, both 150,120 long
- brookweed OZ123623.1 = walnut OZ463952.1: 160 of 160 (160,367 and 160,365 long)
- red alga Caloglossa vieillardii OZ495751.1 = Bostrychia radicans OZ495736.1: 165 of 166 (another laboratory, built from public reads; both live together in mangroves, so a natural companion is possible)
- horseradish OZ278783.1 (Bryonia) and field marigold OZ581601.1 (Erigeron) have no twin in the project.

### STOWAWAYS, step 3: raw reads of the plant cases (29 Dec 2026, 16:36)
raw.py reads the first 60-250 MB of a public run and counts chloroplast reads by plant (31-letter words found in only one of ten plants):
- ERR14231570 Salix phylicifolia | file 11.4 GB, read 101 MB, 13457 reads, 142 million letters, 162 s | {'goldenrod': 391, 'unclear': 3}
- ERR12015729 Samolus valerandi | file 18.6 GB, read 101 MB, 12707 reads, 148 million letters, 153 s | {'brookweed': 1415}
- ERR17468222 Veronica filiformis | file 11.4 GB, read 101 MB, 23164 reads, 301 million letters, 146 s | {'speedwell': 1816}
- ERR13800602 Corylus avellana | file 3.1 GB, read 251 MB, 65026 reads, 787 million letters, 584 s | {'hazel': 2840, 'unclear': 6}
- ERR13800601 Corylus avellana | file 4.2 GB, read 251 MB, 48560 reads, 693 million letters, 369 s | {'hazel': 2533, 'unclear': 3}
- ERR13698294 Armoracia rusticana | file 9.9 GB, read 101 MB, 16130 reads, 260 million letters, 175 s | {'bryony-like': 52, 'horseradish': 2}
- ERR13698296 Armoracia rusticana | file 1.9 GB, read 101 MB, 17719 reads, 160 million letters, 152 s | {'horseradish': 2814}
- ERR18022487 Calendula arvensis | file 30.6 GB, read 101 MB, 21088 reads, 259 million letters, 181 s | {'marigold': 23}
- ERR16908859 Juglans regia | file 26.3 GB, read 101 MB, 20545 reads, 259 million letters, 195 s | {'walnut': 1}
- ERR12015728 Samolus: brookweed 454, walnut 77 (one in seven); ERR14231569 Salix: willow 369, goldenrod 0; ERR17223074 Solidago: goldenrod 192
- So: the older willow run ERR14231570 has goldenrod chloroplasts only (whole-library question, nuclear test to follow).

### STOWAWAYS, step 4: animal mitochondria (same time)
5,855 records against 17,045 RefSeq mitochondria and against each other (net.py, net2.py): 60 flagged. DNA barcodes of the named and the suspected species laid on each (bar.py, bar.json).
RULE fixed now, before the full run on all species (barcode library MIDORI2, one longest CO1 sequence per species):
WRONG = best barcode of the named species (at least two independent ones; if none exist, of its genus) below 93 % AND another species at 97 % or more, OR the named species below 88 % and another FAMILY at 90 % or more. Comparison in 100-letter windows, so that one missing letter does not spoil it.
Corals, sponges, anemones and sea pens evolve slowly: only counted when another family fits at 99 % or more and the named genus at 95 % or less.
Sister species under two names, hybrids and names changed since = "name question", listed apart, not counted.
Passengers with a natural reason (host, prey, parasite) = listed apart as "natural companion?", never called an error.
- Hazel: 5,373 hazel chloroplast reads and 0 speedwell in 500 MB of both public runs (16:43), so the speedwell chloroplast is not DNA from the hazel library: more like a mixed-up file.

### STOWAWAYS, step 5: all 5,855 animal mitochondria against 1.88 million barcodes (29 Dec 2026, 17:02)
Library: MIDORI2 GB274, unique CO1 (Zenodo 10.5281/zenodo.24122066, CC-BY 4.0), 256,086 barcodes touch a record. 5,357 species have their own barcode; 5,102 fit at the first look; 255 looked at closer; 498 without own barcode judged by genus. Lists: judge.json, meta.json (project, sample, runs).
Clear wrong ones include: Egyptian goose = coot, common dace = Stomias gracilis (deep-sea dragonfish; also the RefSeq reference NW_028117713.1), Mekong giant catfish = Cephalopholis argus, Gouldian finch = Lethrinus variegatus, frog Ranoidea cyclorhynchus = Trachinotus baillonii, shorthorn sculpin = Amphiprion clarkii, orange-headed thrush = snipe, song thrush = redwing, rockling = whiting, Bathysaurus mollis = Aphyonus gelatinosus, Hippopus hippopus = Tridacna derasa, Atrina seminuda = Pinna carnea, Gari tellinella = Abra prismatica, sawfly = wax moth, weevils = moths, etc.
Test case the net had to find: Helminthope OZ022541 with placozoan DNA is the slug's meal, published 2024 by the Munich team (their own record). Found. Known, not ours. Ixodiphagus (wasp living in ticks) with Hyalomma aegyptium: host, natural.
### Step 6: raw reads
First runs (raw2.jsonl): dace run holds dace, no dragonfish; sawfly run holds sawfly, no wax moth; Ophion run no moth (file mix-ups?). Weevil run ERR15569689 holds 94 moth reads and no weevil; clam run ERR9959165 holds Tridacna only (sample mix-ups?). Second round with family search (raw2b.py) and ribosomal genes of the nucleus (rdna.py) running.

### STOWAWAYS, step 7: every suspect checked twice (29 Dec 2026, 17:10)
A suspect counts only when several independent barcodes back it AND the whole mitochondrion sits with the suspect's relatives, not with the named animal's (back.py).
DROPPED by this check: Bathysaurus mollis (its whole mitochondrion sits with its own order; the single Aphyonus barcode is the mislabelled one), Gari tellinella, Cryptus viduatorius, Magdalis barbicornis, Virgichneumon (same reason), Codakia, Pomatoschistus quagga, Pseudoceros maximus, Abudefduf sexfasciatus, Nereis zonata (not decided), Cymbastela, Madrepora, Lendenfeldia, Oculina/Cladocora (slow sponges and corals), name changes (Cattania, Lyristes, Agathistoma, Epicodakia, Nicidion, Phyllometra), sister species under dispute (Baetis, Gouania, Ceutorhynchus, Albula, Gillmeria, Eupithecia actaeata, ...).
Natural companions, not errors: Helminthope (its meal, known 2024), Ixodiphagus hookeri (tick host), perhaps Clava multicornis (barnacle) and Tachydromia aemula (midge, prey?).
CLEAR: 24 of another family, 9 of another genus, 6 of another species of the genus = 39 of 5,855 (1 in 150).

### STOWAWAYS becomes WRONG NAME TAGS, step 8 (29 Dec 2026, 17:49)
* Clam OX328115.1 (Hippopus = Tridacna derasa): the genome paper was RETRACTED on 4 Dec 2025 by the journal: "not Hippopus hippopus, but a member of the Tridacna genus" (doi 10.12688/wellcomeopenres.25462.1). Known before us, credit theirs; it is our positive control. The mitochondrion record is still public under the old name.
* Sponge OZ345408.1 (Aplysilla rubra = Oscarella): only a name question (Oscarella rubra is an old name of Aplysilla rubra in WoRMS). DROPPED. So 38, one of them known.
* THE LOST ZERO: four records of OceanOmics name the right animal in their own comment, but carry the species number without its last zero: 80970 -> 8097 (clownfish -> sculpin), 309930 -> 30993 (grouper -> giant catfish), 443730 -> 44373 (dart fish -> frog), 1874220 -> 187422 (emperor fish -> Gouldian finch). My first prediction ("then no record of the group ends in 0") was WRONG: 33 of 371 numbers do end in 0. Only some rows of the upload of 12 Sep 2026 are hit.
* WEEVIL Otiorhynchus rugosostriatus icOtiRugo1 (GCA_982191755.1): the whole genome is a moth. Ribosome genes in the raw reads 63 moth, 0 weevil; 31 chromosomes and 398 million letters, two other Otiorhynchus have 11 and 12 and 1,720 and 968 million; mitochondrion moth.
* New check: 18,493 chromosome-level genomes of animals and plants, size / GC / chromosome number against the genus (size/odd.py). Finds the weevil (control) and Prunus brigantina GCA_964271035.1 = alga Phaeosaccion multiseriatum (project title says so; linked to a sample of a wild apricot).
* New check: project title, sample label and assembly name against the label, 70,330 genomes of animals, plants, fungi (size/paper3.py, NCBI name list with synonyms).

## Step 9 – the reference shelf (rule written 29 Dec 2026, 18:31, before the check was run)
How it started: the "bacterium" blood samples of PRJEB60870 matched Damaraland mole-rat and naked mole-rat equally well. Reason: NCBI's reference NC_027742.1 "Fukomys damarensis" (= KR861699.1) is a naked mole-rat (all 16,342 words identical to naked mole-rat records OZ567077/OZ567016; 40 of 40 independent F. damarensis cytochrome b pieces match KT321364.1 and none NC_027742.1).
So: all 16,018 animal reference mitochondria (RefSeq file of 22 Dec 2026) against 1.88 million different CO1 barcodes (MIDORI2 GB274, unique). First pass: 11,136 have at least 2 independent barcodes of their own species; 300 do not match them and match another species; 24 of them another family, 83 another genus, 193 another species of the genus.
FIRM only if all of these hold:
 a) own species: at least 3 different barcodes from at least 2 batches (letters + first 3 digits of the accession), none closer than about 96.7 % (share of 21-letter words below 0.5);
 b) other species: at least 3 different barcodes from at least 2 batches at about 98.3 % or closer (share 0.7 or more);
 c) at least half of all barcodes of that other species match the reference (0.5 or more);
 d) the own species has a barcode group of its own (two barcodes of different batches that match each other at 0.5 or more), so its name means something;
 e) whole genome: compared with complete mitochondria from other records, the best match along the whole length is not the own species.
LIKELY if a) or b) has only 2, or c)/d) fails. Everything else is dropped. Known cases: search by accession; credit first.

### Results of step 9 (29 Dec 2026, 19:23)
**Control without looking:** all 6 birds my rule flagged under another genus or family are in the expert list of Sangster & Luksenburg 2021 (they worked by hand on birds only); of the 8 birds within a genus 4 are in it, and 3 of the other 4 were submitted after that list. Of 22 cases that open papers had questioned before, all 22 agree with my result. The rule misses many (13 of 19 of their misidentified bird references), so my numbers are a lower bound.
**Reference shelf:** 259 of 16,018 animal reference mitochondria, all 259 live today under that name (checked in NCBI, 161 of them marked "reviewed"): 21 with another family, 87 with another genus, 151 with another species of the same genus. In the first two groups (108) 81 are the wrong animal along the whole genome, 15 only testable by barcode, 12 stitched from two animals. Same-genus cases are listed apart: species can mix in nature or be split later (example Amblyomma cajennense / sculptum), so a different name is not always an error.
Known before: pangolin NC_016008 (Gaudin/Hassanin 2015), milk shark (Sangster & Luksenburg 2021), leeches (2016), Siamese crocodile questioned (Srikulnath, Thapana and Muangmai 2015), 8 birds (2021) and others, see known.json. Of the 108, 14 were questioned in open papers that name the record; I found no earlier report for the other 94 (paywalled papers could hold more).
Dropped by hand: Hemisodorcus rubrofemoratus (old genus name), Napialus hunanensis (the barcodes are wrong: insect hosts filed as their fungus), Gymnocypris waddellii, Barilius barila, Chelon carinatus, Kaloula rugifera, Netuma, Dermogenys (own genome matches), three hybrids, Targalla/Mythimna and Psimada/Paectes pairs (wrong, but true animal unknown).
**Giants, second test (do the words of the genome occur in the reads of a named run? per 1000):**
damselfish filed as Penicillium: damselfish run 9.3, grouper 1.4, catfish 0.5. grouper filed as Mekong giant catfish: grouper 60, damselfish 0.4, catfish 0.5. zander filed as virus: 58.8 of 187 barcode words = Sander lucioperca.
Crossed birds of PRJEB102986 (label of genome / label of sample): Acrocephalus dumetorum / Mixornis gularis 38 against at most 4; Cincloramphus mariae / Crypsirina temia 40 against 3 (barcode 41.7); Cyanoptila cyanomelana / Picus canus 44 against 1; Riparia riparia / Calidris pugnax 39 against 1; Setophaga occidentalis / Criniger calurus 23 against 7 (barcode 30.2); Glareola maldivarum / Phoenicurus phoenicurus 34 against 10 (barcode 36.6); Ficedula mugimaki / Cyanoptila cyanomelana 38 against 9 (barcode 40.8). In all seven the genome belongs to the sample, so the name on the genome is wrong. Eighth pair (Onychognathus morio / Passer diffusus): no reads there, test with other runs under way.
"Bacterium" blood samples of PRJEB60870 = naked mole-rat (the two 'species' matched equally because the Damaraland reference itself is a naked mole-rat).
Weevil BLAST of 30 kb pieces gave no hits even for the mitochondrion: search failed, does not count.

**Last checks (29 Dec 2026, 19:33)**
Eighth crossed pair (GCA_977966525.1, Onychognathus morio on the genome, Passer diffusus on the sample): words found in house sparrow reads 5.0 per 1000, in starling reads 5.5, in the seven other runs 0.7 to 4. Not decided; left out of the count. Run ERR15943836 (Mixornis) gave no barcode words = no answer from barcodes; its genome test (38 against 4) stands alone.
Direct web searches for the eight animals on the picture (lemon shark, pipistrelle, saw-scaled vipers, paper kite, Baird's tapir and others): no earlier report found for these records.

**Gap closed (29 Dec 2026, 19:38)** The search for earlier reports had skipped 80 of the 151 same-genus records. Done now (lit5.py): three more were questioned before: NC_033889 Aporia hippia (2024), NC_067969 Luciola parvula (2025), NC_025568 Myotis davidii (2025). Open papers that mention one of the 259 records: 472, readable 370. For the 108: 195 papers, 176 readable, 14 records questioned.
Warbler genome, whole: 45.4 of 106 barcode words yellow-browed warbler, next 2.2; words found in its own run 28.7 per 1000, other birds at most 5.1.
Groups of the 108, recounted by the name tree: 46 fishes, 25 insects, 7 molluscs, 6 birds, 6 crustaceans, 5 snakes and lizards, 4 worms, 3 mammals, 3 frogs, 2 sharks, 1 lamprey (before: 4 crustaceans and 3 others).

**Lost digit, all samples of the ocean upload (29 Dec 2026, 19:43)** 253 samples of OceanOmics (SAMEA1234503xx to 5xx): title against label (oo3.py): exactly 7 differ and all 7 are a lost last digit. New: SAMEA123450418 Anampses lennardi 1119050 filed as the butterfly Erebia montana 111905; SAMEA123450439 a second Dascyllus trimaculatus filed as Penicillium. 529 genomes of PRJEB123829 (oo2.py): two carry the wrong label (OG682, OG671); other differences are synonyms or their own corrections.
Letters sent 29 Dec: 19:46 the ocean project (seven samples), 19:47 NCBI (108 + 151). Not sent: archive ENA (only a web form), the other owners.
