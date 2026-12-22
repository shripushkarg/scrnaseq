# Single-cell RNA-seq analysis

One script from 10x output to clusters and marker genes, using scanpy: QC, doublet removal, normalization, UMAP, Leiden clustering, and optional batch correction and cell type labels.

![UMAP of the example kidney sample](docs/umap.png)

## Run it

```bash
conda env create -f environment.yaml && conda activate scrnaseq
python analyze.py data/sample2 -o results --max-mito 50
```

Give it several 10x folders and it corrects for sample differences with Harmony:

```bash
python analyze.py path/to/rep1 path/to/rep2 -o results
```

Add `--celltypist-model` with a model for your tissue to label cell types. `python analyze.py --help` lists every option.

## Output

| File | What it is |
|---|---|
| `qc.tsv`, `qc_{sample}.png` | Cells kept at each step, and where the cutoffs fall |
| `umap.png`, `markers.png` | Clusters and their top markers |
| `markers.csv` | Up to 50 marker genes per cluster |
| `processed.h5ad` | Everything, for more work in scanpy |

## Choose the mitochondrial cutoff by eye

The default drops cells above 20% mitochondrial reads. That suits many tissues but not all. The example sample has kidney tubule markers (*Umod*, *Aqp2*, *Slc12a3*), and kidney is naturally high: 20% would remove 69% of its cells, likely including many real tubule cells. The script warns when this happens. Look at `qc_{sample}.png` before settling on a value. Even at 50%, some low-quality cells may remain.

## Data

- `data/sample2`: complete, used above
- `data/sample3_rep2`: **missing its `matrix.mtx.gz`**, so it cannot be loaded
- `data/sample4`: a filtered count table in CSV, which this script does not read

`notebooks/` has the original class notebook on two mouse brain replicates. It reads from a BU cluster path, so it will not rerun elsewhere.
