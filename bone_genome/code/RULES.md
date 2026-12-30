# OSSUARY: the genome of the bacterium that lives in old bones
Written down 30 Dec 2026, 02:07 ET, before any contig was read. Follows from LAZARUS (Finsch's duck, bone_dweller page).

QUESTION. Can the genome of this bacterium be put together from public DNA of old skeletons, and what kind of life does it show?

DATA. Assemblies of old teeth in GenBank that hold most of the duck's pieces (OQOG01, OQOS01: third-party assemblies by EMBL-EBI of project PRJEB26093 data), and Logan's ready-made contigs of the skeleton runs found with the outside list (AncientMetagenomeDir).

METHOD. Contigs of one genome rise and fall together from skeleton to skeleton. For every contig of the start assembly: how much of it is in each other sample (31-letter words). Contigs that follow the duck's contigs are kept.

RULES
1. A contig belongs to the genome only if its profile over the samples correlates with the seed profile at 0.9 or better AND its letters (GC, four-letter words) fit the seeds. Seeds = contigs that share 18-letter words with the duck's bacterial part.
2. Completeness and purity from genes every bacterium has once (ribosomal proteins and others, taken from S. roseum): share found, share found twice with different sequence. "Draft genome" needs >= 50 % found and <= 10 % double (the usual community bar for a medium draft). "Good draft" >= 90 % and <= 5 %.
3. Control A: the same recipe with seeds from another, known bacterium in the same sample must give that bacterium and not a mix. Control B: seeds drawn at random must not give a genome that passes rule 2 by accident more than 1 time in 20.
4. Same species or not: identity of the shared genes between sites. >= 95 % = same species (usual bar).
5. New or known: comparison with all public genomes (Pebblescout WGS, NCBI). "Unknown species" only if no public genome of a grown strain reaches 95 %.
6. Does it eat bone? Looked at only after 1-5: genes that cut collagen (collagenase, families M9, U32, S8 with collagen-binding parts) and that make acid. Counted against 5 relatives from soil, with the numbers shown whatever they say. Having the genes is a hint, not proof.
7. A name is not used in public before Brandon has said yes. A formal name needs a published description; we would call it a working name.

## Log

**30 Dec 07:40-08:20 ET.** Base assemblies fetched (OQOG01, OQOS01 of PRJEB12831; Logan contigs of 91 runs).

1. First recipe (raw log depth, correlation >= 0.9 + GC band) on the OQOG01 base: bin of 5.05 Mb. **Control B failed**: 5 of 20 random-seed draws also grew bins over 4 Mb, median 1.74 Mb. Cause: every contig's depth follows the sample's sequencing depth. Fix: divide each sample by its own median contig depth, then correlate. Bin became 3.60 Mb.
2. Marker instrument written after the rules (the rules fixed the bar, not the alignment). First version counted 15 of 55 markers "twice"; those were short lysine-rich ribosomal proteins matching hundreds of contigs at 40 %. Fixed: markers >= 100 aa, identity >= 0.5, coverage >= 0.5 (36 markers). **Validated: S. roseum's own genome scores 36/36 found, 0 twice.**
3. OQOG01-based bin: 7/36 = 19 % found. **Fails rule 2** (bar 50 %). Cause: ancient dental calculus assembles into very short pieces.
4. Moved to the deepest carrier samples. Logan contigs of ERR6465986 (subfossil horse bone, PRJEB44430), pieces >= 1 kb: 2,922 pieces, 8.99 Mb, N50 4,309. Of that, GC 64-78 % = 6.14 Mb at depth 13.7x; the rest is GC 41 % (the horse). **19/36 = 53 % found, 0 twice: passes rule 2 as a draft genome.**
5. **Control A** (rule 3): seeded with the horse's own mitochondrial genome NC_001640.1, the recipe returns 3 pieces, GC 42 %, none of them in the bacterium's set. Organisms are not mixed. (The planned version, seeding from a named oral bacterium, could not run: no common oral species shares enough exact 18-letter words with this ancient assembly - Tannerella forsythia 1 piece, and 10 candidates all under 0.5 % word sharing.)
6. **Control B** on the horse base: 15 random draws of 9 seeds, 0.01-1.72 Mb each. Best single-copy count 6 %, none within sight of 50 %. Passes (rule allowed at most 1 in 20).
7. **Rule 4** (same species between sites): horse bone vs human dental calculus of PRJEB12831, 206 regions, median 99.7 %. Duck insert vs horse bone organism, 4 regions, 95.5 %. Both at or above the 95 % line.
8. **Rule 5** (new or known): 27 named species of Streptosporangiaceae compared, best is S. roseum at 89.9 %, rest 80-88 %. But the grown, unnamed strain Streptosporangium sp. NPDC006007 (GCF_040614315.1) reaches **97.5 %** over 495 regions. **Not a new species** - a known culturable organism without a species name. No working name needed, so nothing to ask Brandon to approve.
9. **Rule 6** (does it eat bone): collagen-cutting genes counted by distinct places. Bone bacterium 0.33 per Mb; five relatives 0.24-2.03 per Mb (the query source S. roseum highest, as expected). **No evidence of special bone-eating equipment**, and that is published as it stands.
10. A measuring bug worth remembering: ungapped extension gave 36-49 % "identity" for sequences that are really ~95 % identical, because one indel destroys the frame. Banded Smith-Waterman (sw.py), anchored on an exact 18-letter match, gives the right answer.

Page: bone_genome/README.md.
