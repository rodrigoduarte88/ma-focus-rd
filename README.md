ma-focus-rd
=====

A fork of [MA-FOCUS](https://github.com/mancusolab/ma-focus) with a few changes for fine-mapping TWAS results from several tissues at once.

FOCUS and MA-FOCUS were developed by the [Mancuso Lab](https://www.mancusolab.com/) and colleagues. This fork builds on their work. For how the methods work, their inputs and options, example data and prebuilt weight databases, please see the [original repository](https://github.com/mancusolab/ma-focus) and its [wiki](https://github.com/mancusolab/ma-focus/wiki).

> [!WARNING]
> This fork is under development and may contain errors. Please check results carefully before relying on them, and report any problems here.

  [**Acknowledgements**](#acknowledgements)
  | [**Citation**](#citation)
  | [**What this fork changes**](#what-this-fork-changes)
  | [**Installing this fork**](#installing-this-fork)
  | [**Versions**](#versions)
  | [**Licence**](#licence)

## Acknowledgements

Many thanks to Nicholas Mancuso, Zeyun Lu, Ruth Johnson and all the authors of FOCUS and MA-FOCUS for developing these methods and for sharing the software openly. Everything here builds on their work.

This fork is not maintained or endorsed by the original authors. If something goes wrong with it, please raise it here rather than with them.

The original authors ask that their software and results not be used to promote racial discrimination. That request applies to this fork too.

## Citation

If you use this fork, please cite the original papers:

> Mancuso N, Freund MK, Johnson R, Shi H, Kichaev G, Gusev A, Pasaniuc B. [Probabilistic fine-mapping of transcriptome-wide association studies](https://www.nature.com/articles/s41588-019-0367-1). *Nature Genetics* 51, 675-682 (2019).

> Lu Z\*, Gopalan S\*, Yuan D, Conti DV, Pasaniuc B, Gusev A, Mancuso N. [Multi-ancestry fine-mapping improves precision to identify causal genes in transcriptome-wide association studies](https://www.cell.com/ajhg/fulltext/S0002-9297(22)00306-8). *American Journal of Human Genetics* 109(8), 1388-1404 (2022). \*Equal contribution.

and the original software: https://github.com/mancusolab/ma-focus

## What this fork changes

Based on [mancusolab/ma-focus](https://github.com/mancusolab/ma-focus) at commit `f3a38fd` (version 0.803). This fork's version is 0.803+rd1; see [Versions](#versions). Every change is listed in the [comparison with the original code](https://github.com/rodrigoduarte88/ma-focus-rd/compare/master...hair-follicle).

**Fine-mapping**
- Two models with the same Ensembl ID, tissue and method (for example, two genes that mygene mapped to the same ID) are kept apart. Previously, models were grouped by Ensembl ID, tissue, method and panel, so the weights of such models were combined into one, which could stop the region with `index N is out of bounds`.
- New output column `gene_pip_pop1` (and `gene_pip_pop2`, ..., `gene_pip_me` with several ancestries), the last column of the table: the probability that at least one of a gene's models is causal, computed over the same configurations as the model PIPs and repeated on each of the gene's rows. Previously, the output had a PIP for each model but none for the gene as a whole. Without `--tissue`, a gene with models in three tissues got three rows with three separate PIPs. With `--tissue`, only one model per gene was kept. Model PIPs, the null PIP and credible sets are unchanged.

  Why it helps: a gene's models in different tissues usually predict similar expression, so the data cannot tell them apart and the gene's evidence is split between them. Each model's PIP can then be well below the probability that the gene itself is causal. In the example plot below, GENE3's models have PIPs of 0.68, 0.31 and 0.01, while its gene PIP is about 1. The model PIPs answer "through which tissue?" and the gene PIP answers "which gene?". The gene PIP is not the sum of the model PIPs: a configuration that includes two of the gene's models counts once, so it never exceeds 1.
- A region that fails is logged and skipped, and failed regions are listed at the end. Previously, the first failure ended the rest of the chromosome.
- With several ancestries, models are matched across databases by gene ID, tissue and reference panel name, so import each database with the same `--name` and `--tissue`. Previously, models were also matched on their model number, which each database assigns separately, so a gene matched only if it happened to have the same number in every database. With `--tissue`, each population picks its own model for a gene, possibly from a different tissue: the first population's tissue is in `tissue` and the others' in `tissue_pop2`, `tissue_pop3` and so on.

**Importing weights**
- `focus import --no-query` takes each model's Ensembl ID, gene name and (optionally) gene type from `ENSG`, `GENE` and `TYPE` columns in the FUSION `.pos` file, and needs no network access. Previously, every gene was looked up online with mygene, where aliases could give two genes the same Ensembl ID (SRA1, for example, was matched to CYFIP1's ID) and results depended on the current state of the mygene database.

  A `.pos` file for `--no-query` (mock values; columns separated by spaces or tabs; `NA` for a missing value):

  ``` text
  PANEL    WGT                             ID     CHR  P0        P1        N    ENSG             GENE   TYPE
  TissueA  TissueA/TissueA.GENE1.wgt.RDat  GENE1  3    45100000  45120000  250  ENSG00000000001  GENE1  protein_coding
  TissueA  TissueA/TissueA.GENE2.wgt.RDat  GENE2  3    45300000  45340000  250  ENSG00000000002  GENE2  lncRNA
  TissueA  TissueA/TissueA.OLD3.wgt.RDat   OLD3   3    45600000  45610000  250  ENSG00000000003  GENE3  protein_coding
  ```

  - `WGT`, `ID`, `CHR`, `P0` and `P1` are the usual FUSION columns; `PANEL` and `N` are not used. `WGT` paths are relative to the folder that holds the `.pos` file.
  - `ENSG` is required, and each Ensembl ID may appear only once per file.
  - `GENE` is the name used in the output and plots, in place of `ID`. In the third row, an outdated symbol in `ID` (`OLD3`) is reported as `GENE3`. If `GENE` is `NA`, the Ensembl ID is used.
  - Write `NA` rather than leaving a field empty. Runs of spaces or tabs count as one separator, so an empty field would shift the columns after it; the import stops and names the line instead.
  - `TYPE` is optional (for example `protein_coding`).

  ``` bash
  focus import TissueA.pos fusion --no-query --tissue TissueA --name MyPanel --output my_weights
  ```

- When only the top1 model is usable, the import now stores that model's cross-validation p-value. Previously, it stored the p-value of a different model type, the last one checked.
- `focus import` prints a line for each model it adds, e.g. `Added 12 of 180: COMT (ENSG00000093010)`, with or without `--no-query`. Previously, it reported progress only every 250 models.

**Plots**
- The y-axis shows -log10(p). Previously, it showed the natural log labelled as -log10(p), which overstated significance about 2.3-fold.
- One 300 dpi PNG per region on a white background, a numbered tile under each model for its tissue, and a "PIP by tissue" panel alongside, with gene PIPs underneath. The title gives the genome build (GRCh37 or GRCh38) when the regions come from `--locations 37:...` or `38:...`. If two panels in a database share a tissue name, the panel name (`--name`) is added to tell them apart. With a single tissue in the database, the tiles and the "PIP by tissue" panel are left out, and the gene names sit directly under the dots. Previously, the scatter plot, the correlation heatmap and its colour bar were drawn as three separate figures, turned into pixel images, stacked, and saved as a picture inside a PDF. The x-axis showed only gene names, so a gene with models in several tissues appeared several times with no tissue shown.
- `focus finemap --plot-highlight TISSUE` colours one tissue in the plots. It changes the plots only, not the results. It is new, to make a tissue of interest easy to spot among many.
- Text in Arial when available. opencv and seaborn are no longer needed. Previously, the plots used matplotlib's default font, seaborn drew the heatmap, and opencv rotated it into a triangle and padded the colour bar.

Example plot, made from mock data with `--plot-highlight skin`:

![Example plot made from mock data](docs/example_plot.png)

On the left, each model in the region is drawn with its TWAS -log10(p), its PIP (dot size and colour) and a numbered tile for its tissue. Underneath is the correlation of predicted expression between models. On the right, the same PIPs are arranged by tissue, with each gene's PIP across all its tissues at the bottom. GENE3's PIP is split between its skin (0.68) and whole-blood (0.31) models, while its gene PIP is about 1.

**Compatibility**
- Works with numpy 1.24 and later. Previously, it failed on numpy 1.24+, which removed `np.bool`, `np.float` and `np.warnings`.

## Installing this fork

You need [conda](https://docs.conda.io/) or [mamba](https://mamba.readthedocs.io/).

``` bash
git clone -b hair-follicle https://github.com/rodrigoduarte88/ma-focus-rd.git
cd ma-focus-rd
mamba env create -f environment.yml    # or: conda env create -f environment.yml
conda activate ma-focus-rd
pip install --no-deps .
focus finemap --help                    # the options should include --plot-highlight
```

- The environment pins pandas 1.3.5 and SQLAlchemy 1.3.24, because the database code does not work with SQLAlchemy 2. `--no-deps` stops pip from upgrading them.
- R and rpy2 are needed only to import FUSION weights (`focus import`). mygene is needed only when importing without `--no-query`.
- mscorefonts provides Arial, which Linux does not have; without it the plots use Liberation Sans or DejaVu Sans, and the log says so. To add it to an existing environment: `mamba install -c conda-forge mscorefonts`.
- To update later: run `git pull` in the `ma-focus-rd` folder, then `pip install --no-deps --force-reinstall .` with the environment active.
- To install a fixed version, clone its tag instead of the branch, for example `git clone -b v0.803+rd1 ...`. The header of every run's screen output and `.log` file shows the version (`FOCUS v0.803+rd1`), as does `python -c "import pyfocus; print(pyfocus.VERSION)"`.

To use the original software instead, follow the installation instructions in the [original repository](https://github.com/mancusolab/ma-focus).

## Versions

| Version | Changes |
|---------|---------|
| 0.803+rd1 | First release of this fork: everything under [What this fork changes](#what-this-fork-changes). |

## Licence

GPL-3.0, the same licence as the original (see [LICENSE](LICENSE)).
