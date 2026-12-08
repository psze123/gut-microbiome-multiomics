"""Independent cohort direction checks, respecting pairing, tissue and data scale."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "00_setup"))
from init_env_and_probe import ROOT
import gzip
import io
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

def save_statistics(symbols, effect, se, p, dof, name, n):
    out = pd.DataFrame({"Symbol": symbols, "log2_effect": effect, "SE": se, "pvalue": p})
    ok = np.isfinite(out.pvalue)
    out["padj"] = np.nan
    out.loc[ok, "padj"] = multipletests(out.loc[ok, "pvalue"], method="fdr_bh")[1]
    out["ci95_low"] = out.log2_effect - stats.t.ppf(.975, dof) * se
    out["ci95_high"] = out.log2_effect + stats.t.ppf(.975, dof) * se
    out["n"] = n
    out.to_csv(ROOT / f"results/tables/M3_{name}_validation.tsv", sep="\t", index=False, na_rep="NA")
    print(name, out.shape, "FDR<0.05", (out.padj < .05).sum())

def main():
    with gzip.open(ROOT / "data/raw/GSE26051/GSE26051_series_matrix.txt.gz", "rt") as f:
        x = pd.read_csv(io.StringIO("".join(l for l in f if not l.startswith("!"))), sep="\t", index_col=0)
    with gzip.open(ROOT / "data/raw/GSE26051/GPL570.annot.gz", "rt") as f:
        text = f.read()
    ann = pd.read_csv(io.StringIO(text[text.index("ID\t"):].split("!platform_table_end")[0]), sep="\t", dtype=str)
    ann = ann.dropna(subset=["Gene symbol"])
    ann = ann[~ann["Gene symbol"].str.contains("///", regex=False)].set_index("ID")
    x = x.loc[x.index.intersection(ann.index)]
    assert (x.to_numpy() > 0).all()
    # GEO submitter GCOS intensities are linear; aggregate probes without using group labels.
    log = np.log2(x)
    log["Symbol"] = ann.loc[log.index, "Gene symbol"]
    log = log.groupby("Symbol").median()
    meta = pd.read_csv(ROOT / "data/processed/GSE26051_phenotypes.tsv", sep="\t")
    pairs = meta.pivot(index="donor", columns="disease_state", values="gsm")
    assert len(pairs) == 23 and not pairs.isna().any().any()
    shoulder_donors = meta.loc[(meta.disease_state == "Lesional") & meta.tissue.str.contains("Suspraspinatus"), "donor"]
    for label, pairing in [("GSE26051_all_23_pairs", pairs), ("GSE26051_shoulder_15_pairs", pairs.loc[shoulder_donors])]:
        delta = log[pairing.Lesional].to_numpy() - log[pairing["Non-lesional"]].to_numpy()
        n = delta.shape[1]
        effect = delta.mean(axis=1)
        se = delta.std(axis=1, ddof=1) / np.sqrt(n)
        p = stats.ttest_1samp(delta, 0, axis=1).pvalue
        save_statistics(log.index, effect, se, p, n-1, label, n)
    pairs.to_csv(ROOT / "results/tables/M3_GSE26051_pair_mapping.tsv", sep="\t")
    log.to_parquet(ROOT / "data/processed/GSE26051_log2_gene_intensities.parquet")
    norm = pd.read_csv(ROOT / "data/raw/GSE298211/GSE298211_norm_counts.txt.gz", sep="\t")
    meta = pd.read_csv(ROOT / "data/processed/GSE298211_phenotypes.tsv", sep="\t")
    meta["library"] = meta.description.str.extract(r"Library name: (\S+)", expand=False)
    shoulder = meta[meta.tissue == "Shoulder"]
    a = shoulder.loc[shoulder.disease_state == "symptomatic", "library"].tolist()
    b = shoulder.loc[shoulder.disease_state == "asymptomatic", "library"].tolist()
    assert len(a) == len(b) == 3
    norm = norm.dropna(subset=["Gene name"])
    log = np.log2(norm[a+b] + 1)
    log["Symbol"] = norm["Gene name"]
    log = log.groupby("Symbol").median()
    va, vb = log[a].var(axis=1)/len(a), log[b].var(axis=1)/len(b)
    se = np.sqrt(va+vb)
    dof = (va+vb)**2 / (va**2/(len(a)-1)+vb**2/(len(b)-1))
    p = stats.ttest_ind(log[a], log[b], axis=1, equal_var=False).pvalue
    save_statistics(log.index, (log[a].mean(axis=1)-log[b].mean(axis=1)).to_numpy(), se.to_numpy(), p, dof.to_numpy(), "GSE298211_shoulder", 6)
    shoulder[["gsm", "library", "disease_state", "tissue"]].to_csv(ROOT / "results/tables/M3_GSE298211_shoulder_mapping.tsv", sep="\t", index=False)

if __name__ == "__main__":
    main()
