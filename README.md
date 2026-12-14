# InDelRecCoV

Data and Python scripts for *Recurrent recombination and insertion–deletion events shape the genome-wide evolutionary history of the Coronaviridae family* by Luis Daniel González-Vázquez, David Ferreiro, Filipe Pereira and Miguel Arenas.

The repository contains a concatenated alignment of 65 reference genomes, genome annotations, rooted phylogenies, LDhat estimates and IndelMIP reconstructions. The scripts generate Figures 1, 2, 3, 6 and S3 from these data. The [ABC resources](#approximate-bayesian-computation) include the R scripts and simulation files for the indel rate analyses.

## Installation

The scripts were tested with Python 3.11. From the repository root, create a virtual environment and install the dependencies in [requirements.txt](requirements.txt).

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows, use `py -3.11 -m venv .venv` and activate the environment with `.venv\Scripts\Activate.ps1` in PowerShell.

## Generate the figures

Run any of the following commands independently. Each script reads the supplied data and creates the `figures/` directory automatically. Each figure is saved as a PDF and a 300 dpi PNG.

| Figure | Content | Command | Output name |
| --- | --- | --- | --- |
| 1 | Genome organization and gene annotations | `python scripts/generate_figure_1.py` | `Figure_1` |
| 2 | Rooted maximum likelihood tree with bootstrap support | `python scripts/generate_figure_2.py` | `Figure_2` |
| 3 | Population recombination rate along the concatenated alignment | `python scripts/generate_figure_3.py` | `Figure_3` |
| 6 and S3 | Inferred deletions at representative genus nodes and across the full phylogeny | `python scripts/generate_figure_6.py` | `Figure_6` and `Figure_S3` |

Figure 1 uses coordinates within each genome. Hatched boxes indicate gene assignments based on homology. Figures 3, 6 and S3 use positions in the concatenated alignment, which spans 71,920 columns. Figure 6 shows the four genera in the study, with the root separating Alphacoronavirus and Betacoronavirus from Gammacoronavirus and Deltacoronavirus.

## Data files

All inputs for the Python scripts are in [data/](data/).

| File | Contents |
| --- | --- |
| [genome_annotations.csv](data/genome_annotations.csv) | One row per reference genome. The first four fields give the species, short identifier, genus and genome length. Each subsequent group of three fields gives a feature's start, end and homology flag. |
| [aln_coronaviridae.fasta](data/aln_coronaviridae.fasta) | Concatenated nucleotide alignment of the 65 reference genomes. |
| [treerooted.raxml.support](data/treerooted.raxml.support) | Rooted tree in Newick format with bootstrap support values for Figure 2. |
| [treerooted.nwk](data/treerooted.nwk) | The same rooted topology with internal node identifiers matching the IndelMIP records and event table. |
| [res_full.txt](data/res_full.txt) | Tab-separated LDhat estimates for each alignment position, with the mean, median and lower and upper limits of the 95% interval. |
| [outputmip.fasta](data/outputmip.fasta) | Binary IndelMIP sequences for 65 tips and 64 internal nodes. A zero represents a gap and a one represents a nucleotide. |
| [all_events_1_10_100.txt](data/all_events_1_10_100.txt) | Tab-separated table of 4,301 node-level deletion records used in Figures 6 and S3. |

## Check the deletion event table

Figures 6 and S3 use the supplied event table directly. To regenerate it from the binary IndelMIP records and the named tree, run the following command.

```bash
python scripts/process_indelmip_results.py
```

At the three prompts, enter `1` for the preprocessing percentage, `10` for the matching tolerance percentage and `100` for the minimum deletion length in nucleotides. These are the values encoded in the input table's filename.

The script writes two tab-separated files to `results/`. Each run replaces the generated tables and leaves the supplied files in `data/` unchanged.

| Output | Expected records | Contents |
| --- | ---: | --- |
| `results/all_events.txt` | 4,301 | All retained records across the tree, including 3,717 classified as `Ancestral`. |
| `results/new_events.txt` | 584 | Records classified as `New`. |

Each row gives the node identifier, start and end positions, length and state. Positions are one-based and inclusive. The classification compares each node with its immediate reconstructed ancestor. A matching deletion is labelled `Ancestral`. The script assigns `New` when it finds no match or when the node is the root. A deletion inherited by several descendants can therefore appear in multiple rows.

## Approximate Bayesian computation

[Access the ABC scripts, input data and simulations on the University of Vigo's OneDrive](https://universidadevigo-my.sharepoint.com/:f:/g/personal/luisdaniel_gonzalez_uvigo_gal/IgA_glwF291TS5bPb-CEwF6RAaBM2z-kVsCe7JYPCrtTYaU?e=LIk7S8).

The ABC analyses cover four datasets, combining whole genomes or the spike gene with either the Coronaviridae family or SARS-CoV-2. The external materials are organized into two groups.

- **Indel_ABC_estimation** contains R scripts and input files for model selection, insertion and deletion rate estimation, and validation.
- **Indel_Simulations** contains simulated alignments under the binomial and truncated Zipf indel length models. Each dataset has one `.tar.xz` archive per model.

## Contact

[Luis Daniel González-Vázquez](mailto:luisdaniel.gonzalez@uvigo.es) · CINBIO, University of Vigo
