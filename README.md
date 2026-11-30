# T4 phage gene trees in *E. coli*

How similar are the versions of selected T4 phage recognition and defense genes across strains of *E. coli*, and which strains carry closely related versions?

The project began by asking how conserved these genes are (present or absent in each strain). It now goes one step further: for each gene, compare the actual protein sequences across strains and draw a **gene tree** that groups strains whose versions of the gene are most alike.

## What a gene tree is

For one gene, say `ompC`, we have one protein sequence from each strain that carries it. A gene tree is a branching diagram built from those sequences:

- Each **tip** (leaf) is one strain's copy of the gene.
- Tips that sit close together on short branches have nearly identical sequences.
- Long branches mean many differences; a tip far from the rest is an unusual version of the gene.
- Groups that split off together (clades) are families of similar variants.

Getting from sequences to a tree takes three steps:

1. **Collect** one protein per strain for the gene (already done by `extract_genes.py`, see Known issues).
2. **Align** the proteins with MAFFT, which lines up matching positions so that sequences of different length can be compared position by position.
3. **Build the tree** from the alignment (FastTree or IQ-TREE), then **draw it** (Biopython's `Bio.Phylo` with matplotlib).

Coloring the tips by phylogroup (from `ezclermont`) shows at a glance whether a gene's variants follow the strains' ancestry or cut across it, which would hint at the gene moving between strains.

## Deliverable

A basic tree figure for at least one gene, with the alignment and tree file that produced it. Suggested order:

1. Start with a gene present in nearly every strain and without the multiple-copy problem, such as `waaC` or `hldE`.
2. Use a subsample of strains (around 50, spread across phylogroups) for a readable figure. A 612-tip tree is fine to compute but hard to read.
3. Repeat for the more variable genes (`ompC`, `hsdS`, `gmrSD`) once the multiple-copy issue is resolved (done, see Choosing one protein per strain).

Stretch goal: a strain tree from the core genome, drawn next to a gene tree, to compare the gene's history with the strains' history.

## Repository layout

| Path | Contents | In git? |
| --- | --- | --- |
| `data_pipeline/` | The pipeline, listed in order below | Yes |
| `panels/` | Which genomes are used: accession lists, ANI clusters, representatives | Yes |
| `results/` | Small result tables, such as the gene presence/absence matrix | Yes |
| `data/` | Downloaded genomes, about 10 GB | Empty folder only, filled by the pipeline |
| `genes/` | One protein FASTA per target gene, about 2 MB | Empty folder only, filled by the pipeline |

Tree outputs (input sequences, alignments, Newick tree files) go in `trees/`, created by `build_trees.py`. Figures go in `figures/`.

### `panels/`

| File | Contents |
| --- | --- |
| `accessions_large.txt` | The 1000 sampled RefSeq complete genomes. Committed so that the sample stays fixed as NCBI adds genomes |
| `representatives.txt` | The 612 assemblies kept after dereplication, one per cluster |
| `derep_clusters.tsv` | Every assembly's cluster, strain name, and whether it is the representative |

## Setup

Use WSL (Ubuntu terminal) on Windows or Terminal on macOS. Native Windows conda will not work, because `mafft` and `blast` have no Windows builds.

The commands below are the same on Linux, WSL and macOS (Apple Silicon and Intel).

**1. Install conda**, if `conda --version` doesn't already work there. On WSL, this is separate from any conda installed on Windows. The command picks the right installer for your system. Answer yes to initializing conda, then reopen the terminal.

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh"
```

**2. Get the project and create the environment.**

```bash
git clone https://github.com/Jasonstutter/CS_189_Project_v2.git
cd CS_189_Project_v2
conda env create -f environment.yaml
conda activate t4-conservation
```

On WSL, Windows folders are under `/mnt/c`, so you can `cd` to an existing copy instead of cloning.

If you already created the environment, pick up changes with `conda env update -f environment.yaml`.

The main tools (`ncbi-datasets-cli`, `skani`, `blast`, `mafft`) are pinned to exact versions in `environment.yaml`, so everyone gets the same ones.

## Getting the data

The data is too large to commit, so re-create it with two commands. The download takes roughly 10 minutes and needs about 10 GB of disk space.

```bash
bash data_pipeline/download_data_v2.sh
python data_pipeline/extract_genes.py
```

Each script finds the repository root itself, so they can be run from any folder. If the download is interrupted, rerun it and it resumes from the last finished batch.

## Pipeline

| Step | Script | Reads | Writes |
| --- | --- | --- | --- |
| 1. Download | `data_pipeline/download_data_v2.sh` | `panels/accessions_large.txt` | `data/ecoli/`, `data/strain_map.tsv` |
| 2. Dereplicate (optional) | `data_pipeline/dereplicate.sh`, which calls `data_pipeline/derep.py` | `data/ecoli/` | `data/ani_edges.tsv`, `panels/representatives.txt`, `panels/derep_clusters.tsv` |
| 3. Extract genes | `data_pipeline/extract_genes.py` | `data/ecoli/`, `data/strain_map.tsv`, `panels/representatives.txt` | `genes/*.faa`, `results/gene_status.tsv`, `results/gene_candidates.tsv`, `panels/reference_proteins.faa` |
| 4. Phylogroups (optional) | `data_pipeline/assign_phylogroups.py` | `data/ecoli/` | `results/phylogroups.tsv` |
| 5. Align and build trees | `data_pipeline/build_trees.py` | `genes/*.faa` | `trees/<gene>.input.faa`, `.aln.faa`, `.nwk` |
| 6. Draw trees | `data_pipeline/plot_trees.py` | `trees/*.nwk`, `results/phylogroups.tsv` | `figures/<gene>.png`, `figures/<gene>.fan.png` |
| 7. Lineage signal | `data_pipeline/lineage_signal.py` | `trees/`, `results/phylogroups.tsv` | `results/lineage_signal.tsv`, `figures/lineage_signal.png` |
| 8. Presence by phylogroup | `data_pipeline/presence_by_phylogroup.py` | `results/gene_status.tsv`, `results/phylogroups.tsv` | `results/presence_by_phylogroup.tsv`, `figures/presence_heatmap.png` |

Steps 2 and 4 can be skipped because their results are committed. Rerun step 2 only to change the clustering, such as the ANI cutoff. It overwrites the committed files in `panels/`.

### Choosing one protein per strain

Many strains have several candidates for a gene: related copies (paralogs) such as extra OmpC-family porins, or a second type I restriction system. A tree needs the same gene (the ortholog) from every strain, so `extract_genes.py` BLASTs every candidate against a reference protein and keeps the closest. References come from K-12 MG1655, which is in the download but not a representative. `gmrSD` and `wbbL` are missing or broken in MG1655, so their reference is the protein seen most often among strains with a single candidate. The references are saved in `panels/reference_proteins.faa`.

For the restriction genes, hits fall into two clear groups: 40 to 100% identity over the whole reference (K-12's system and its variants) and 20 to 30% identity over about half of it (other restriction families that share one domain). Only the first group counts as the gene (at least 35% identity over at least 80% of the reference); the rest are recorded as `other`. The 40 to 50% `hsdS` group is kept: it is the same family with different target recognition domains, meaning it recognizes a different DNA sequence.

Dereplication clusters genomes at 99.9% ANI (single linkage). NCBI's collection contains large clonal groups from outbreak and surveillance sequencing, which would otherwise weight every estimate by sequencing effort.

### Building trees

```bash
python data_pipeline/build_trees.py                 # every gene in genes/, all strains
python data_pipeline/build_trees.py waaC hldE       # chosen genes
python data_pipeline/build_trees.py waaC --n 50     # 50 random strains, for a readable labelled figure
python data_pipeline/build_trees.py waaC --n 50 --seed 7   # a different 50
python data_pipeline/plot_trees.py                  # draw every tree, coloured by phylogroup
```

For each gene, `build_trees.py` drops sequences more than 20% away from the gene's median length, aligns the rest with MAFFT, builds a tree with FastTree (LG model) and roots it at the midpoint. It skips genes with fewer than 20 sequences (`rnlA`, `wbbL`). `plot_trees.py` draws a fan of every tip for each tree, plus a labelled tree for trees of up to 120 tips.

The `.nwk` files can also be opened in [iTOL](https://itol.embl.de) or FigTree for interactive viewing.

### Measuring whether a tree follows phylogroups

```bash
python data_pipeline/lineage_signal.py
python data_pipeline/presence_by_phylogroup.py
```

`lineage_signal.py` counts the fewest phylogroup changes needed to explain the tip colours on each tree (Fitch parsimony), then shuffles the colours across the tips 999 times and counts again. Shuffling keeps how many strains are in each phylogroup but breaks any link to the tree. The signal is scaled from 0 (no better than shuffled) to 1 (every phylogroup forms its own clade), and the p-value is the share of shuffles with as few changes as the real tree.

`presence_by_phylogroup.py` tabulates the percent of strains in each phylogroup carrying each gene and tests whether presence depends on phylogroup (chi-square statistic with a permutation p-value, Cramér's V as effect size, Benjamini-Hochberg correction across genes).

## Results so far

`results/gene_status.tsv` has one row per strain and one column per gene:

| Value | Meaning |
| --- | --- |
| `ok` | Found by gene symbol, same family as the K-12 reference |
| `ok:prod` | Found by product description only, same family |
| `other` | Annotated as this gene, but only a distant relative of the reference (another restriction family) or not similar at all |
| `pseudo` | Annotated, but has no protein (pseudogene) |
| `-` | Not found |

`results/gene_candidates.tsv` records, for each strain and gene, how many candidates there were, which was kept, and its identity and coverage against the reference.

Presence across the 612 lineages (`ok` or `ok:prod`), and how strongly each gene tree follows phylogroups (`results/lineage_signal.tsv`):

| Gene | Role | Found | % | Distinct proteins in tree | Lineage signal | p |
| --- | --- | --- | --- | --- | --- | --- |
| waaC | LPS core | 612 | 100.0 | 95 | 0.66 | < 0.001 |
| waaF | LPS core | 612 | 100.0 | 52 | 0.33 | < 0.001 |
| waaG | LPS core | 611 | 99.8 | 65 | 0.69 | < 0.001 |
| hldE | LPS core | 610 | 99.7 | 42 | 0.20 | < 0.001 |
| ompC | Receptor | 605 | 98.9 | 102 | 0.78 | < 0.001 |
| hsdM | Restriction | 78 | 12.7 | 17 | 0.46 | < 0.001 |
| hsdR | Restriction | 78 | 12.7 | 23 | 0.25 | < 0.001 |
| hsdS | Restriction | 72 | 11.8 | 17 | 0.45 | < 0.001 |
| gmrSD | Restriction | 47 | 7.7 | 5 | -0.02 | 1.0 |
| mcrB | Restriction | 39 | 6.4 | 9 | 0.20 | 0.013 |
| mcrC | Restriction | 39 | 6.4 | 7 | 0.15 | 0.042 |
| rnlA | Abortive infection | 6 | 1.0 | | | |
| wbbL | LPS (O-antigen) | 5 | 0.8 | | | |
| lit | Abortive infection | 0 | 0.0 | | | |

Distinct proteins and lineage signal are counted over tips with a known phylogroup. `rnlA` and `wbbL` are in too few strains for a meaningful tree.

What the numbers say:

- **Receptors follow ancestry.** `ompC` and most LPS core genes have the strongest signal: strains with similar versions share a phylogroup.
- **K-12-type restriction genes follow it more weakly, and their presence depends on phylogroup.** `hsdRMS` is in 36% of phylogroup D strains but 3% of B1 and none of G (Cramér's V about 0.3, q < 0.001, `figures/presence_heatmap.png`). Within the trees, one `hsdS` protein is exactly identical in 22 strains from phylogroups A, B1, B2, D and F, which points to recent movement between strains: those lineages diverged long ago, and their core genes differ.
- **A low signal can mean "too conserved to tell".** `hldE` and `waaF` have few distinct proteins, so their trees cannot separate phylogroups well. `gmrSD` has only 5 distinct proteins across 32 strains in 6 phylogroups: the score cannot be computed meaningfully, but a near-identical protein shared across distant phylogroups is itself a sign of horizontal transfer.

## Known issues

- **Protein trees have limited resolution:** the conserved genes have few distinct proteins (see the table), so many strains sit on the same tip. DNA sequences would add synonymous changes and resolve more of the tree.
- **The reference defines the gene:** restriction genes count only when they belong to K-12's family. Strains with a different type I system are recorded as `other`, not absent, and are not in the trees. For `gmrSD` the reference is the most common protein, not a studied one.
- **`gmrSD` length variant:** 15 of the 47 `gmrSD` proteins are a 590 aa form (median 436 aa) that passes the family filter but is dropped by the length filter in `build_trees.py`.
- **`lit` at 0% is not a real absence:** 52 of the 63 K-12 genomes in cluster 3 carry `lit`, but the cluster's representative (DH10B) does not. The product patterns also miss its annotation, "cell death peptidase Lit". More generally, one representative stands in for its whole cluster, so accessory gene calls can depend on which genome was picked.

## Packages

Installed by `environment.yaml`:

| Package | What it does here |
| --- | --- |
| ncbi-datasets-cli | Downloads genomes and annotations from NCBI (the `datasets` and `dataformat` commands) |
| skani | All-vs-all ANI between genomes, for dereplication |
| unzip | Unpacks the archives that `datasets` downloads |
| blast | Finds each gene's protein in each strain by sequence similarity |
| mafft | Aligns each gene's proteins across strains, the input to tree building |
| biopython | Reads and writes FASTA files and alignments; `Bio.Phylo` reads and draws trees |
| numpy, pandas | Calculations and tables |
| matplotlib, seaborn | Plots, including tree figures and gene by strain heatmaps |
| jupyterlab | Notebooks |
| ezclermont | Assigns strains to phylogroups (needs nucleotide genomes), for coloring tree tips |
| fasttree | Builds an approximate maximum-likelihood tree from an alignment in seconds |

For better trees later, not installed yet:

| Package | What it would do |
| --- | --- |
| iqtree | Slower, more rigorous trees with branch support values, if we want publication-quality trees |
| trimal | Trims poorly aligned columns before tree building |

```bash
conda install -c conda-forge -c bioconda iqtree trimal
```

May be useful later:

| Package | When we would need it |
| --- | --- |
| ete3 or toytree | Nicer tree figures (colored clades, labels, side-by-side trees) than `Bio.Phylo` |
| gffutils | Looking up genes in annotation (GFF) files, if plain pandas parsing gets awkward |
| logomaker | Sequence logo plots of conserved positions |
| pymsaviz | Drawing alignments as figures |
| pyhmmer | More sensitive search, if BLAST misses divergent genes such as hsdS |
