Written 2026-12-22 before opening any spectra from PXD051212 (Rhodnius prolixus gut membranes).
Question: in NC_050328, which amino acid is at AGG in the real proteins?
Rule fixed in advance: all 19 readings of AGG compete, plus all other proteins and reversed decoys. A spectrum counts only if it beats every decoy
in the mitochondrial group and its runner-up by 4 or more (arth_pepclass.py, same rule as for the yeasts).
Prediction: peptides read as Lys (or cut directly after AGG, which fits Lys or Arg), none read only as Ser.
If nothing passes, the result is "not tested", not support. If a Ser-only peptide passes, the claim is in trouble for this species.
Best candidates: ND4 AHVEAPISGSMILAGVLLK, ND4 MPMVFVHFWLPK, ND1 VGYMGIMQPFSDGIK, ND1 VLGYIQLR, ND5 MMDYGWGEFLISK, ND5 MVYGNFLYLSNNYIK.
Same trap to watch: a nuclear copy of the gene would read AGG as Arg, which also makes trypsin cut there. Only peptides that contain the AGG residue tell Lys from Arg.

## Result (15:45): NOT TESTED
Two whole runs (El7664b, El7668b: 128,672 usable spectra, about 21,000 identified in the first at 1% error). No peptide of any mitochondrial-made protein passed the rule. The best matches in that group were decoys. No support and no evidence against.
