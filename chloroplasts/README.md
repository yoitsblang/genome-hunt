# Two plants in one genome, and other mix-ups in the official chloroplast collection

**In short.** Scientists name plants from their DNA by comparing it with an official reference collection. I compared all 15,212 reference chloroplast genomes in it with one another. 23 of them are stitched together from two plants: the official genome of the Shasta daisy is one fifth hollyhock. Another 51 carry the DNA of a different plant than the one on the label: the official genome of ashwagandha, a widely sold medicinal plant, is that of the Jerusalem cherry.

These are mistakes in records, not strange plants. Nothing here says that a daisy in a garden contains hollyhock.

![One genome, two flowers](figures/two_flowers.png)

## 1. Stitched genomes

![The 23 stitched genomes](figures/stitched.png)

In each of these, the plant on the label is right for most of the genome, and one or two pieces come from a plant of another family.

- Inside the piece, the other plant matches at 99 to 100 % in 21 of the 23, and at about 96 % in two (the rose family in the lousewort, grass of Parnassus in the gentian). For those two the exact source is probably not in the collection.
- On both sides of the piece, the plant's own relatives match again.
- For 18 of the 23 species there are complete chloroplast genomes made independently, 55 in all. **None of the 55 carries the foreign piece.** If the piece were a natural part of the plant, they should.
- For the Shasta daisy no second genome exists. Two sister daisies match it at 100 % (median) outside the piece and 78 % inside.

So the likely cause is a mix-up of samples or computer files, or a bit of a neighbour's DNA that ended up in the wrong assembly. Two of the plants, the lousewort and the eyebright, are parasites that can take up genes from other plants. A natural transfer would be exciting there, but the second lousewort genome does not have the foreign piece, and the eyebright has no second genome to check.

[All pieces, with positions](data/stitched.csv) · [The 55 independent genomes](data/second_genomes.csv)

## 2. The wrong plant under the name

![Four of the 51](figures/wrong_plant.png)

In 51 records nearly the whole genome belongs to another plant: 29 times to another family, 22 times to another genus of the same family. As an independent test I compared the genes *matK* and *rbcL*, which are used as name tags for plants, with separate records of the named species. Right names agree at 99.6 to 100 %. In these records *matK* agrees at 63 to 97 %. For six records no such gene record exists, and they rest on the whole-genome comparison alone.

Some of the mix-ups seem to have an ordinary human reason. The two plants share a name:

| Label on the record | DNA in the record | Name they share |
|---|---|---|
| Ashwagandha (*Withania somnifera*) | Jerusalem cherry (*Solanum pseudocapsicum*) | both are called [winter](https://en.wikipedia.org/wiki/Withania_somnifera) [cherry](https://en.wikipedia.org/wiki/Solanum_pseudocapsicum) |
| Indian sarsaparilla (*Hemidesmus indicus*) | a greenbrier (*Smilax*) | both are called [sarsa](https://en.wikipedia.org/wiki/Hemidesmus_indicus)[parilla](https://en.wikipedia.org/wiki/Smilax) |
| Borneo camphor tree (*Dryobalanops aromatica*) | a cinnamon close to the true camphor tree | both are [camphor](https://en.wikipedia.org/wiki/Dryobalanops_aromatica) [trees](https://en.wikipedia.org/wiki/Camphor) |
| *Gynura cusimbua* | Malabar spinach (*Basella alba*) | both are called 木耳菜 in Chinese ([1](https://www.iplant.cn/info/Gynura%20cusimbua), [2](https://zh.wikipedia.org/wiki/落葵)) |
| Catnip (*Nepeta cataria*) | basil (*Ocimum basilicum*) | in Henan, basil is sold as [荆芥](https://m.thepaper.cn/newsDetail_forward_24592705), the name of catnip |
| A boxwood (*Buxus megistophylla*) | a spindle tree (*Euonymus*) | both are called [大叶黄杨](https://www.sohu.com/a/295109538_477232) |

That is my explanation, not a proven one. Nobody has told me how the samples were chosen.

Others: the pothos vine (*Epipremnum aureum*) holds a calla lily, the brown seaweed *Chorda filum* holds eelgrass, and one legume and one orchid, sent in eleven days apart, seem to have changed places.

**State on 29 December 2026.** One record was corrected by its owners on 18 December (*Timonius* is now a cinnamon). For three more, the authors have already replaced their own record with a right one, but the reference copy still shows the old sequence (*Cyclamen persicum*, *Nyctocalos pinnatum*, *Acicarpha tribuloides*). In one case only the reference copy has the wrong name (*Pteris vittata*). The other 46 are unchanged.

[All 51 records](data/wrong_plant.csv)

## Who saw what first

- A [2025 study of plant chloroplast genomes](https://arxiv.org/abs/2504.20034) listed 33 outliers. 16 of the 51 wrong names here are among them, and the credit for those is theirs.
- *Cypripedium macranthos*, an orchid whose record holds a hosta, was pointed out in [2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4641739). It is still there.
- The odd *Limonium tenellum* genome was suspected of a faulty assembly in [2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8032645), the mayapple genome was left out of a study in [2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8770955) because it did not fit, and the ashwagandha genome was left out as doubtful in [2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12234071).
- Bacterial pieces in three chloroplast genomes were reported in [2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8793683).

I found no earlier search for genomes stitched from two plants across the whole collection, and no report naming the second plant in any of the 23. 135 papers mention these records. I searched the text of 120 of them for doubts about a genome; I cannot rule out that I missed one.

## Why it matters

135 papers in Europe PMC mention at least one of these 74 records. Most use them as one of many plants in a family tree, where one odd genome does little harm. It matters more when the record is the reference: for checking what is in a herbal product, for a DNA test of a food or a pollen sample, or for a study of that one plant.

## How it was done

1. Every genome was cut into short words of 21 letters. For each stretch I looked for the genomes that share most of them.
2. Candidates were compared letter by letter, in steps of 500 letters, with the closest relatives and with the possible donor.
3. For each stitched genome I looked for other genomes of the same species.
4. For each wrong name I ran the gene test described above.
5. All 25 foreign pieces were checked again with NCBI's own search program, BLAST, against all public DNA sequences ([result](data/blast.csv)). It names the same plants. The plant on the label turns up with that piece only in the doubtful record itself and, for the Tiantai hornbeam, in one more record from the same department.

**How much is missed.** I planted 750 foreign pieces in healthy genomes and searched again. The search found 63 % of pieces with 600 letters, 81 % with 1,000, 83 % with 2,000, 93 % with 5,000 and 97 % with 10,000. It cannot see a piece from a plant of the same family, so the true number of stitched genomes is higher.

**Left out on purpose.** About 30 records where only the genus name changed, algae that share pieces naturally, and two weak cases (*Tetraena simplex*, *Cressa cretica*).

**Weaker cases among the 51.** *Vicatia thibetica*, *Rheum wittrockii* and *Bauhinia glauca* var. *hupehana* match a close neighbour genus, so the reason may be a naming question. *Corydalis bungeana* is mostly a violet, with some real *Corydalis* stretches.

## Files

- [data/](data) tables
- [code/](code) the scripts, as run
- [code/RULES.md](code/RULES.md) the plan written before the search, and what changed

The genomes were made by other research groups, and most of their records are in good order: I found nothing wrong with 99.5 % of them. Photos in the figures are from Wikimedia Commons, with names and licences on the pictures.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed. If you see a mistake, please open an issue.*
