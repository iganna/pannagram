# Experimental ARG diagnostics

Run from inst/arg on one aligned FASTA region. Use unique IDs (first token),
ACGT, IUPAC ambiguity codes for unknowns and - for inferred gaps. Only use
regions where gaps represent biological absence. No HDF5 reader yet.

    python3 diagnose.py prepare region.fa panel

This exports complete biallelic SNP columns in 1-based MSA coordinates.
Adjacent haplotypes are paired in phased GT fields (even count required).
REF is alphabetical. Use unpolarized inference. No flanking mask is applied.
Run SINGER separately and convert retained draws to tskit tree sequences.
Verify the order against panel.samples and the coordinate transform against
known VCF markers before scoring. Use the same FASTA. The example assumes
trees starting at zero with VCF POS 1 mapped to position 0.

    python3 -m pip install tskit==0.6.4
    python3 test_diagnose.py
    python3 diagnose.py score region.fa panel.samples --origin 0 draw*.trees > scores.tsv

All output intervals are zero-based, end exclusive. Each draw is reported
separately. For withheld variable bases and runs of the same presence pattern
(1 present, 0 gap, ? unknown), steps is unordered parsimony on the local tree.
Excess is steps minus the number of observed alleles plus one. Multiple roots
give NA. Zero can reflect limited information. A run crossing tree boundaries
has multiple rows sharing start and end. Do not sum those as independent events.
A tree change is not proof of recombination at that coordinate. MSA column
distance is a provisional proxy that can be distorted by large insertions.
