# Inversions

To find inversions and plot them, run the following command:

```bash
features -path_project ${PATH_PROJECT} -synteny -inv -inv_plot
```

- `-inv` – find inversions in the alignment.
- `-inv_len LEN` – minimal length of an inversion (default: 1000).
- `-inv_plot` – show inversions on the synteny plots; requires `-inv` and `-synteny`.

## Output

Tables are in `${PATH_PROJECT}/features/inversions/`.

**`inversions.txt`** – one row per inversion:

- **id** – ID of the inversion: `INV_<chromosome>_id_<number>`
- **chr** – chromosome number
- **beg.out, beg.in, end.in, end.out** – positions in the pangenome. The region from `beg.in` to `end.in` is inverted in every genome with the inversion; from `beg.out` to `end.out` is its maximal extent
- **columns of genomes** – orientation of the region:  
  - `1` – the same as in the pangenome coordinate  
  - `-1` – inverted  
  - `0` – no data

Nested inversions are listed separately, and their orientation is given relative to the region around them.

**`inversions_complex.txt`** – junctions of breakpoints that are not explained by inversions, e.g. transpositions.

## Plots

Synteny plots with inversions, `inversions_chr*.png`, are in `${PATH_PROJECT}/plots/inversions/`.  
A frame marks an inversion in every genome that has it:
- **Inversions shared by several genomes** have their own colors and are labeled with the last number of the ID: `1` for `INV_20_id_1`.
- **Inversions of a single genome** have dark blue frames without labels.

The example shows chromosome 20 of 28 cichlid genomes with inversions longer than 100 kb (`-inv_len 100000`):

<div style="width: 70%;">
<p align="left">
  <img src="images/inversions.png" style="width:100%; object-fit:cover;"/>
</p>
</div>

Two large neighbouring inversions (`1` and `2`) are shared by several genomes, while the third one is present only in `fDipLim2`.
