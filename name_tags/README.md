# Wrong name tags: genomes filed under the wrong animal

**In short.** Almost every DNA test works by comparing a sample with public records that carry a name. I checked whether the names on those records are right. Seven whole genomes, among them a songbird filed as a soil bacterium and a fish filed as a mold, belong to something else entirely. Seven more bird genomes carry the name of another bird. And in the official reference collection of animal mitochondria, 108 of 16,018 records hold an animal of a different genus or family than the label says.

These are mistakes in filing, the kind that happens in every big collection. The DNA itself is good. All the records below were still public under these names on 29 December 2026.

![Whole genomes under a wrong name](figures/giants.jpg)

## 1. Whole genomes

| Record | Label | What the DNA is | How I know |
|---|---|---|---|
| GCA_982553065.1 | a soil bacterium, *Aeromicrobium fastidiosum* | yellow-browed warbler, 1.2 billion letters | its barcode gene region is that of this warbler; the sample is described as a bird |
| GCA_965260645.1 | a heat-loving microbe, *Thermoanaerobacter* | a wild American grape, *Vitis berlandieri* | the sample says so and the DNA matches grape |
| GCA_902459835.1 | a fish virus | the zander, the fish the virus infects | barcode gene; the description speaks of the fish |
| GCA_990208332.1 | a mold, *Penicillium janthinellum* | threespot damselfish | matches raw data of this fish from another laboratory, not those of two other fishes |
| GCA_990208390.1 | Mekong giant catfish | peacock grouper | the same test, with raw data of another grouper of this species |
| GCA_964271035.1 | Alpine apricot tree | an alga, *Phaeosaccion multiseriatum* | the project title names the alga; no match to apricot or its relatives |
| GCA_982191755.1 | strawberry root weevil, a beetle | a small moth, species still open | 63 ribosome reads of a moth, none of a weevil; 31 chromosomes where two sister weevils have 11 and 12 |

A bacterium has a few million letters. A record of 1.2 billion letters called a bacterium is the easiest of these to spot, once somebody lists all genomes by size.

**Seven crossed birds.** In one large bird project the name on the genome and the name on the sample disagree for eight birds. I compared each genome with the raw data of every sample. In seven cases the genome belongs to the bird on the sample, so the name on the genome is the wrong one. The sand martin's genome, for example, is that of a ruff, a wading bird. The eighth pair could not be decided.

[Whole genomes](data/whole_genomes.csv) · [Crossed birds](data/crossed_birds.csv)

### The lost last digit

Every species has a number in the public name list. In some records the last digit of that number is missing. The threespot damselfish is number 50790. Without the zero it is 5079, and that is a mold.

In one large upload of ocean animals this happened to 7 of 253 samples. The titles of the samples still name the right fish:

| Title of the sample | Number | Filed as | Number without the last digit |
|---|---|---|---|
| threespot damselfish (two samples) | 50790 | a mold | 5079 |
| peacock grouper | 309930 | Mekong giant catfish | 30993 |
| blue-and-yellow wrasse | 1119050 | a butterfly, *Erebia montana* | 111905 |
| Clark's anemonefish | 80970 | a sculpin | 8097 |
| smallspotted dart | 443730 | a frog | 44373 |
| variegated emperor | 1874220 | Gouldian finch | 187422 |

The grape comes from another laboratory and lost an 8 (2983818 became 298381).

I first guessed that every number ending in zero from the ocean upload would be damaged. That was wrong: many of them are fine.

[All eight cases](data/lost_digit.csv)

## 2. The reference shelf

![Wrong animals on the reference shelf](figures/shelf.jpg)

NCBI picks one mitochondrial genome per species as the reference. I compared all 16,018 animal references with 1.88 million barcode sequences that other people had sent in, and then with about 1,800 complete genomes from other records.

- 11,136 of the references have at least two independent barcodes of their own species. Nearly all of them fit.
- **108 hold an animal of another genus (87) or another family (21).** In 81 of them the whole genome is the other animal, 12 are stitched together from two animals, and 15 could be tested by barcode only. I call 93 firm and 15 likely.
- Another 151 fit a different species of the same genus. I list them apart. Related species can mix in nature, and a species is sometimes split in two after the record was made, so a different name is not always a mistake.

Some of the 108:

| Reference | Label | What the DNA is |
|---|---|---|
| NC_027742.1 | Damaraland mole-rat | naked mole-rat |
| NC_088543.1 | common pipistrelle, a bat | Savi's pipistrelle |
| NC_072260.1 | lemon shark | blacknose shark |
| NC_060591.1, NC_060592.1, NC_063589.1 | three saw-scaled vipers | common adder |
| NC_058310.1 | a bee fly | a wood-eating cockroach |
| NC_041412.1 | a grasshopper | house fly |
| NC_068690.1 | a frog from India, *Limnonectes khasianus* | American bullfrog |
| NC_052757.1 | round goby | a deep-water fish, *Schedophilus medusophagus* |
| NC_046590.1 | basa, *Pangasius bocourti* | striped catfish |
| NC_026288.1 | brown mussel | a much smaller mussel, *Mytilaster solisianus* |
| NC_030376.1 | paper kite butterfly | plain tiger butterfly |
| NC_053358.1 | cowpea weevil | pea weevil |

By group the 108 are 46 fishes, 25 insects, 7 mollusks, 6 birds, 6 crustaceans, 5 snakes and lizards, 4 worms, 3 mammals, 3 frogs, 2 sharks and a lamprey.

One of them led to all the rest. Some blood samples filed as a bacterium matched the naked mole-rat and the Damaraland mole-rat equally well, which made no sense. The reason was that the Damaraland reference is itself a naked mole-rat. Forty independent gene pieces of real Damaraland mole-rats fit another record of that species, KT321364.1, and none fits the reference.

[The 108](data/reference_shelf_other_genus_or_family.csv) · [The 151 within a genus](data/reference_shelf_same_genus.csv)

## 3. Mitochondria from the big genome projects

Large projects now read whole genomes of thousands of species, and each comes with its mitochondrion as a separate record. Of 5,855 such records 38 belong to another animal (about 1 in 150): 23 to another family, 9 to another genus and 6 to another species. The Egyptian goose record holds a coot, and the common dace holds a deep-sea dragonfish. Two cockle and clam records have changed places. Where I could look into the raw data, the reads of 8 records hold the right animal, so only a file was mixed up. In 5 the reads hold the other animal, so the sample itself was.

Six plant samples show the same thing in their chloroplasts: a willow record holds goldenrod, and a hazel record holds speedwell.

[The 38 mitochondria](data/mitochondria_of_genome_projects.csv) · [Plants](data/plants.csv)

## How sure is this

- **Fixed rule.** For the reference shelf I wrote down what counts as firm before running the check: several barcodes of the other animal from separate submissions, several barcodes of the named animal that do not fit, and agreement along the whole genome. A second route, for animals with few barcodes of their own, was added after the first run and gave 27 of the 108. The full log is in [code/RULES.md](code/RULES.md).
- **A test against experts.** Sangster and Luksenburg checked bird mitochondria by hand in 2021. All six birds I found under another genus or family are in their list too. Of my eight birds within a genus four are in it, and three of the other four were sent in after their paper.
- **It misses a lot.** Of 19 wrong bird references from their list that are still in the collection, my rule finds 6. So 108 is a lower limit.
- **Barcodes can be wrong too.** In several cases the barcode carried the wrong name and the genome was right, for instance insects filed under the name of the fungus that lives in them. I removed 8 references by hand for such reasons, and also hybrids.
- **Four stay nameless.** The reference of the true armyworm (NC_064392.1), a farm pest, fits none of the 127 barcodes of that moth. It and three other moths (NC_070292.1, NC_064531.1, NC_064532.1) are not counted, because I could not tell which moth is in them.
- **What failed.** An online search with large pieces of the moth genome gave no result at all, so it proves nothing. One of the eight crossed birds stayed open.

## Who saw what first

- **Birds:** [Sangster and Luksenburg 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8462277), including the shelduck whose reference is a mallard. The [milk shark](https://pmc.ncbi.nlm.nih.gov/articles/PMC7954409) is theirs too.
- **Chinese pangolin**, whose reference is a Malayan pangolin (in the list of 151): [2015](https://comptes-rendus.academie-sciences.fr/biologies/articles/10.1016/j.crvi.2015.02.003).
- **Giant clam** in the genome projects: the authors' paper was [retracted](https://doi.org/10.12688/wellcomeopenres.25462.1) for this reason on 4 December 2025.
- **Others:** [three leeches](https://pmc.ncbi.nlm.nih.gov/articles/PMC4866719), a [turtle](https://pmc.ncbi.nlm.nih.gov/articles/PMC3576373), a [sculpin](https://pmc.ncbi.nlm.nih.gov/articles/PMC5574479), a [frog](https://pmc.ncbi.nlm.nih.gov/articles/PMC6389187), a [tree frog](https://pmc.ncbi.nlm.nih.gov/articles/PMC11942598), a [mudskipper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10858209), a [gourami](https://pmc.ncbi.nlm.nih.gov/articles/PMC7800780), a [louse fly](https://pmc.ncbi.nlm.nih.gov/articles/PMC13014960), a [butterfly](https://pmc.ncbi.nlm.nih.gov/articles/PMC11297774), a [firefly](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406331) and a [bat](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701354). The [Siamese crocodile](https://koreascience.kr/article/JAKO201508949924530.page?lang=en) had been questioned as well.
- In all, 14 of the 108 and 12 of the 151 had been questioned before, and my result agrees with each of them. For the other 94 of the 108 I found no earlier report. I could read 176 of the 195 open papers that mention one of the 108, and none behind a paywall, so some may have been noticed before.

Others have measured how common such errors are. A [2019 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6842603) of barcode records found that under 1 % of names are wrong at the level of the genus, which fits what I see here. Recent tools look for [foreign DNA mixed into a genome](https://link.springer.com/10.1186/s13059-024-03198-7) and for [barcodes that do not fit](https://www.mdpi.com/1424-2818/17/3/186). I found no earlier list of wrong names for the whole animal reference collection.

## Why it matters

At least 472 open papers mention one of the 259 references. In a family tree with hundreds of animals one wrong name does little. It matters when the record is the yardstick: for telling from a cup of river water which fish live there, for checking what fish is on a plate, or for identifying a snake or a shark in a wildlife case. With these references a perfect sample of a lemon shark would not match "lemon shark".

## Data, pictures and code

- `data/` all tables. In the reference tables, `best_genome_own` and `best_genome_other` are the shares of 21-letter words found in another complete genome of the named species and of the other one.
- `code/` the scripts as run (set the paths first), and the log with the rules.
- Barcodes: [MIDORI2](https://doi.org/10.5281/zenodo.24122066), GenBank release 274 (CC BY 4.0). Genomes: NCBI, ENA and DDBJ. All were made by other research groups.
- Photos: iNaturalist users, licences CC0, CC BY and CC BY-SA, cropped. [Every photo, its author and its page](data/photo_credits.csv). The two picture sheets may be shared under CC BY-SA 4.0 with those credits.

**State.** The ocean project (the seven samples) and NCBI (the reference shelf) were told on 29 December 2026.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.* If you own one of these records and I am wrong about it, please open an issue and I will correct the page.
