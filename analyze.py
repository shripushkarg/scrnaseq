#!/usr/bin/env python
"""Single-cell RNA-seq: QC, doublets, normalization, clustering, UMAP and marker genes.

  python analyze.py data/sample2 -o results
  python analyze.py runs/rep1 runs/rep2 -o results      # Harmony corrects between samples

Each input is a 10x folder holding matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz.
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import anndata as ad  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import scanpy as sc  # noqa: E402


def outliers(values, n_mads, upper_only=False):
    """Flag values more than n_mads median absolute deviations from the median."""
    median = np.median(values)
    mad = np.median(np.abs(values - median))
    high = values > median + n_mads * mad
    return high if upper_only else high | (values < median - n_mads * mad)


def load(path):
    for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
        if not (Path(path) / name).exists():
            raise SystemExit(f"{path} has no {name}")
    adata = sc.read_10x_mtx(path)
    adata.var_names_make_unique()
    return adata


def plot_qc(adata, max_mito, path):
    fig, ax = plt.subplots(figsize=(7, 5))
    for keep, color, label in ((True, "#257de0", "kept"), (False, "#c4c4c4", "removed")):
        obs = adata.obs[adata.obs["outlier"] != keep]
        ax.scatter(obs["pct_counts_mt"], obs["n_genes_by_counts"], s=5, c=color, label=f"{label} ({len(obs):,})")
    ax.axvline(max_mito, color="#191919", lw=1, ls="--")
    ax.set(yscale="log", xlabel="Mitochondrial reads (%)", ylabel="Genes detected")
    ax.legend(frameon=False)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def qc(adata, max_mito, seed, plot_path):
    """Set per-sample cutoffs from the data, because fixed ones rarely suit every tissue."""
    # Human symbols are MT-, mouse mt-.
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, inplace=True)
    adata.obs["outlier"] = (
        outliers(adata.obs["log1p_total_counts"], 5)
        | outliers(adata.obs["log1p_n_genes_by_counts"], 5)
        | outliers(adata.obs["pct_counts_mt"], 5, upper_only=True)
        | (adata.obs["pct_counts_mt"] > max_mito)
        | (adata.obs["n_genes_by_counts"] < 200)
    )
    n_start = adata.n_obs
    plot_qc(adata, max_mito, plot_path)
    over = (adata.obs["pct_counts_mt"] > max_mito).mean()
    if over > 0.2:
        print(f"WARNING: --max-mito {max_mito:g} alone removes {over:.0%} of cells. Tissues such as kidney and heart "
              f"are naturally high in mitochondrial reads. Check {plot_path} before trusting this cutoff.")
    adata = adata[~adata.obs["outlier"]].copy()
    n_qc = adata.n_obs
    # Doublets form within a capture, so this must run before samples are combined.
    sc.pp.scrublet(adata, random_state=seed)
    adata = adata[~adata.obs["predicted_doublet"]].copy()
    return adata, {"cells loaded": n_start, "after QC": n_qc, "after doublet removal": adata.n_obs}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("samples", nargs="+", type=Path)
    p.add_argument("-o", "--out", type=Path, default=Path("results"))
    p.add_argument("--max-mito", type=float, default=20, help="hard cap on percent mitochondrial reads (default 20)")
    p.add_argument("--resolution", type=float, default=0.6, help="Leiden resolution (default 0.6)")
    p.add_argument("--n-pcs", type=int, default=30)
    p.add_argument("--celltypist-model", help="for example Mouse_Isocortex_Hippocampus.pkl; pick one for your tissue")
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    names = [s.name for s in a.samples]
    if len(set(names)) != len(names):
        raise SystemExit("sample folder names must be unique")

    kept, lines = {}, ["sample\tcells loaded\tafter QC\tafter doublet removal"]
    for name, path in zip(names, a.samples):
        raw = load(path)
        kept[name], n = qc(raw, a.max_mito, a.seed, a.out / f"qc_{name}.png")
        lines.append("\t".join([name, *map(str, n.values())]))
    (a.out / "qc.tsv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    adata = ad.concat(kept, label="sample", index_unique="-", join="inner")
    sc.pp.filter_genes(adata, min_cells=3)
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    many = len(names) > 1
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample" if many else None)
    sc.tl.pca(adata, n_comps=a.n_pcs, random_state=a.seed)
    rep = "X_pca"
    if many:
        sc.external.pp.harmony_integrate(adata, "sample")
        rep = "X_pca_harmony"
    sc.pp.neighbors(adata, use_rep=rep, random_state=a.seed)
    sc.tl.umap(adata, random_state=a.seed)
    sc.tl.leiden(adata, resolution=a.resolution, flavor="igraph", n_iterations=2, directed=False, random_state=a.seed)
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers = markers[(markers["pvals_adj"] < 0.05) & (markers["logfoldchanges"] > 1)]
    markers.groupby("group", observed=True).head(50).to_csv(a.out / "markers.csv", index=False)

    colors = ["leiden"] + (["sample"] if many else []) + ["pct_counts_mt"]
    if a.celltypist_model:
        import celltypist

        celltypist.models.download_models(model=a.celltypist_model)
        pred = celltypist.annotate(adata, model=a.celltypist_model, majority_voting=True)
        adata.obs["cell_type"] = pred.predicted_labels["majority_voting"]
        colors.insert(1, "cell_type")
    sc.pl.umap(adata, color=colors, show=False, frameon=False, ncols=2)
    plt.savefig(a.out / "umap.png", dpi=150, bbox_inches="tight")
    plt.close()
    sc.pl.rank_genes_groups_dotplot(adata, n_genes=3, standard_scale="var", show=False)
    plt.savefig(a.out / "markers.png", dpi=150, bbox_inches="tight")
    adata.write_h5ad(a.out / "processed.h5ad", compression="gzip")
    print(f"{adata.n_obs} cells, {adata.obs['leiden'].nunique()} clusters. Results in {a.out}/")


if __name__ == "__main__":
    main()
