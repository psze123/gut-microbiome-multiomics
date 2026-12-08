"""Age- and sex-adjusted negative binomial differential expression; positive log2FC indicates degenerative > traumatic."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "00_setup"))
from init_env_and_probe import ROOT, SEED, sha256
import json
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from sklearn.decomposition import PCA

def main():
    np.random.seed(SEED)
    annotation = pd.read_csv(ROOT / "data/raw/annotation/Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol", "type_of_gene"], dtype={"GeneID": str}).drop_duplicates("GeneID").set_index("GeneID")
    audit = {}
    patient_sets = {}
    for gse in ["GSE180836", "GSE180857"]:
        target = ROOT / f"results/tables/M3_{gse}_degenerative_vs_traumatic_DEGs.tsv"
        checkpoint = ROOT / f"reports/{gse}_analysis_checkpoint.json"
        input_path = ROOT / f"data/raw/{gse}/{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz"
        meta_path = ROOT / f"data/processed/{gse}_phenotypes.tsv"
        fingerprints = {"counts": sha256(input_path), "metadata": sha256(meta_path), "script": sha256(__file__)}
        if checkpoint.exists() and target.exists():
            previous = json.loads(checkpoint.read_text())
            if previous["inputs"] == fingerprints and previous["output_sha256"] == sha256(target):
                audit[gse] = previous["audit"]
                print(gse, "completed analysis checkpoint", flush=True)
                continue
        counts = pd.read_csv(input_path, sep="\t", index_col=0).T
        counts.columns = counts.columns.astype(str)
        meta = pd.read_csv(meta_path, sep="\t", index_col="gsm").loc[counts.index]
        assert counts.index.equals(meta.index) and counts.index.is_unique and counts.columns.is_unique
        assert np.isfinite(counts.to_numpy()).all() and (counts.to_numpy() >= 0).all() and (counts.to_numpy() == np.floor(counts.to_numpy())).all()
        assert not meta[["age", "sex", "condition"]].isna().any().any()
        meta["age"] = pd.to_numeric(meta["age"])
        meta["age_centered"] = meta.age - meta.age.mean()
        meta["patient"] = meta.title.str.extract(r"(RCT-\d+)", expand=False)
        patient_sets[gse] = set(meta.patient)
        min_group = int(meta.condition.value_counts().min())
        keep = (counts >= 10).sum(axis=0) >= min_group
        filtered = counts.loc[:, keep].astype(int)
        print(gse, "samples", len(meta), "genes", filtered.shape[1], "groups", meta.condition.value_counts().to_dict(), flush=True)
        dds = DeseqDataSet(counts=filtered, metadata=meta[["age_centered", "sex", "condition"]], design="~ age_centered + sex + condition", n_cpus=1, refit_cooks=True)
        design = np.asarray(dds.obsm["design_matrix"])
        assert np.linalg.matrix_rank(design) == design.shape[1]
        dds.deseq2()
        ds = DeseqStats(dds, contrast=["condition", "Degenerative", "Traumatic"], alpha=0.05, n_cpus=1)
        ds.summary()
        res = ds.results_df.copy()
        res.index.name = "GeneID"
        res["ci95_low"] = res.log2FoldChange - 1.959963984540054 * res.lfcSE
        res["ci95_high"] = res.log2FoldChange + 1.959963984540054 * res.lfcSE
        allres = pd.DataFrame(index=counts.columns).join(res).join(annotation)
        allres.index.name = "GeneID"
        allres["passed_expression_filter"] = keep
        allres["analysis_status"] = np.where(~keep, "low_count_filtered", np.where(allres.pvalue.isna(), "not_testable_or_Cooks_filtered", np.where(allres.padj.isna(), "independent_filtered", "tested")))
        allres.to_csv(target, sep="\t", na_rep="NA")
        norm = pd.DataFrame(dds.layers["normed_counts"], index=filtered.index, columns=filtered.columns)
        norm.to_parquet(ROOT / f"data/processed/{gse}_normalized_counts.parquet")
        log = np.log2(norm + 1)
        top = log.var().nlargest(min(2000, log.shape[1])).index
        pc = PCA(n_components=2, random_state=SEED)
        coords = pd.DataFrame(pc.fit_transform(log[top]), index=meta.index, columns=["PC1", "PC2"])
        coords.join(meta[["condition", "age", "sex", "patient"]]).to_csv(ROOT / f"results/tables/M3_{gse}_PCA.tsv", sep="\t")
        meta[["condition", "age", "sex", "bmi", "patient"]].assign(library_size=counts.sum(axis=1)).to_csv(ROOT / f"results/tables/M3_{gse}_sample_QC.tsv", sep="\t")
        audit[gse] = {"samples": len(meta), "groups": meta.condition.value_counts().to_dict(), "sex_by_group": pd.crosstab(meta.condition, meta.sex).to_dict(), "age_by_group": meta.groupby("condition").age.agg(["mean", "min", "max"]).to_dict(), "genes_input": counts.shape[1], "genes_fit": filtered.shape[1], "genes_pvalue": int(res.pvalue.notna().sum()), "genes_padj": int(res.padj.notna().sum()), "padj_lt_005": int((res.padj < .05).sum()), "nominal_p_lt_005_absLFC_gt_05": int(((res.pvalue < .05) & (res.log2FoldChange.abs() > .5)).sum()), "formula": "~ age_centered + sex + condition", "pca_variance": pc.explained_variance_ratio_.tolist(), "design_rank": int(np.linalg.matrix_rank(design)), "patients": meta.patient.tolist()}
        checkpoint.write_text(json.dumps({"inputs": fingerprints, "output_sha256": sha256(target), "audit": audit[gse]}, indent=2), encoding="utf8")
    audit["paired_patient_count"] = len(set(audit["GSE180836"]["patients"]) & set(audit["GSE180857"]["patients"]))
    (ROOT / "reports/M3_model_summary.json").write_text(json.dumps(audit, indent=2), encoding="utf8")

if __name__ == "__main__":
    main()
