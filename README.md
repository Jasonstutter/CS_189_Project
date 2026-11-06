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
3. Repeat for the more variable genes (`ompC`, `hsdS`, `gmrSD`) once the multiple-copy issue is resolved.

Stretch goal: a strain tree from the core genome, drawn next to a gene tree, to compare the gene's history with the strains' history.

## Repository layout

| Path | Contents | In git? |
| --- | --- | --- |
| `data_pipeline/` | The pipeline, listed in order below | Yes |
| `panels/` | Which genomes are used: accession lists, ANI clusters, representatives | Yes |
| `results/` | Small result tables, such as the gene presence/absence matrix | Yes |
| `data/` | Downloaded genomes, about 10 GB | Empty folder only, filled by the pipeline |
| `genes/` | One protein FASTA per target gene, about 2 MB | Empty folder only, filled by the pipeline |

Tree outputs (input sequences, alignments, Newick tree files, figures) go in `trees/`, created by `build_trees.py`.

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
| 3. Extract genes | `data_pipeline/extract_genes.py` | `data/ecoli/`, `data/strain_map.tsv`, `panels/representatives.txt` | `genes/*.faa`, `results/gene_status.tsv` |
| 4. Align, build and draw trees | `data_pipeline/build_trees.py` | `genes/*.faa` | `trees/<gene>.input.faa`, `.aln.faa`, `.nwk`, `.png` |

Step 2 can be skipped because its results are committed. Rerun it only to change the clustering, such as the ANI cutoff. It overwrites the committed files in `panels/`.

Dereplication clusters genomes at 99.9% ANI (single linkage). NCBI's collection contains large clonal groups from outbreak and surveillance sequencing, which would otherwise weight every estimate by sequencing effort.

### Building trees

```bash
python data_pipeline/build_trees.py waaC hldE       # chosen genes, 50 random strains each
python data_pipeline/build_trees.py                 # every gene in genes/
python data_pipeline/build_trees.py waaC --n 0      # all strains (big figure)
python data_pipeline/build_trees.py waaC --seed 7   # a different random subsample
```

For each gene, the script drops sequences more than 20% away from the gene's median length (these are usually a different gene, such as the two `gmhB` sequences recorded as `hldE`), picks a random subsample of strains, aligns them with MAFFT, builds a tree with FastTree (LG model), roots it at the midpoint and saves a PNG. It skips genes with fewer than 4 sequences and warns for the genes affected by the multiple-candidate issue below.

The `.nwk` files can also be opened in [iTOL](https://itol.embl.de) or FigTree for interactive viewing.

## Results so far

`results/gene_status.tsv` has one row per strain and one column per gene:

| Value | Meaning |
| --- | --- |
| `ok` | Found by gene symbol |
| `ok:prod` | Found by product description only |
| `pseudo` | Annotated, but has no protein (pseudogene) |
| `-` | Not found |

Presence across the 612 lineages:

| Gene | Found | % |
| --- | --- | --- |
| waaC | 612 | 100.0 |
| waaF | 612 | 100.0 |
| hldE | 612 | 100.0 |
| waaG | 611 | 99.8 |
| ompC | 605 | 98.9 |
| hsdS | 490 | 80.1 |
| hsdM | 438 | 71.6 |
| hsdR | 293 | 47.9 |
| mcrC | 189 | 30.9 |
| gmrSD | 179 | 29.2 |
| mcrB | 157 | 25.7 |
| rnlA | 9 | 1.5 |
| wbbL | 5 | 0.8 |
| lit | 0 | 0.0 |

`rnlA` and `wbbL` are in too few strains for a meaningful tree.

## Known issues

- **Multiple candidates per gene (blocks trees for some genes):** many strains have more than one match for a gene, and `extract_genes.py` keeps the first by coordinate, which is arbitrary. This affects `ompC` (about 400 strains), `hsdS`, `hsdM`, `waaG` and others. A tree built from these files could place the wrong paralog (for example `ompN` instead of `ompC`), so this must be resolved before aligning those genes. One option is to keep the candidate with the best BLAST hit to a reference protein such as K-12's.
- **Product patterns catch other genes:** the product pass also runs on CDSs that already have a different gene symbol, so it picks up `gmhB`, `rfaJ` and `ompN`. In strains DS566-2 and FWSEC0007, `hldE` is a pseudogene and `gmhB` was recorded in its place, so `hldE` is really 610 of 612. Drop those two strains from the `hldE` tree.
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
