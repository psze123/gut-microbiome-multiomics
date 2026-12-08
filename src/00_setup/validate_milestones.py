"""Validate cohort sample tables, bulk differential expression outputs, and Figure 3 assets."""
import json
import subprocess
import numpy as np
import pandas as pd
from PIL import Image
from init_env_and_probe import ROOT


def main():
    outcomes = {}
    pip = subprocess.run([str(ROOT / ".venv/Scripts/python.exe"), "-m", "pip", "check"], capture_output=True, text=True)
    outcomes["pip_check"] = {"returncode": pip.returncode, "message": pip.stdout.strip()}
    assert pip.returncode == 0
    ena = pd.read_csv(ROOT / "data/raw/clinical_16s_PRJNA1512149/ena_run_manifest.tsv", sep="\t")
    assert len(ena) == 121 and ena.sample_accession.nunique() == 121 and ena.run_accession.nunique() == 121
    assert ena.sample_alias.str.startswith("RCT").sum() == 60 and ena.sample_alias.str.startswith("Control").sum() == 61
    outcomes["ena_group_check"] = "PASS: 60 RCT / 61 Control unique samples"
    plasma = pd.read_csv(ROOT / "results/tables/M0_plasma_metabolites_reported.tsv", sep="\t")
    assert len(plasma) == 9 and plasma.metabolite.nunique() == 9
    hubs = pd.read_csv(ROOT / "results/tables/M3_dRCT_GREG_hubs.tsv", sep="\t", na_values="NA")
    assert len(hubs) == 24 and not hubs.duplicated(["gse", "GeneID"]).any()
    for gse in ["GSE180836", "GSE180857"]:
        d = pd.read_csv(ROOT / f"results/tables/M3_{gse}_full_funnel.tsv", sep="\t", na_values="NA")
        assert len(d) == 39376 and d.GeneID.is_unique
        for col in ["pvalue", "padj"]:
            assert d[col].dropna().between(0, 1).all()
        fitted = d[d.pvalue.notna()]
        assert np.isfinite(fitted[["log2FoldChange", "lfcSE", "stat"]].to_numpy()).all()
        assert (fitted.lfcSE > 0).all()
        assert np.allclose(fitted.log2FoldChange / fitted.lfcSE, fitted.stat, rtol=1e-6)
        tier2 = d[d.Tier == "Tier 2"]
        assert (tier2.pvalue < 0.05).all() and (tier2.log2FoldChange.abs() > 0.5).all() and tier2.external_shoulder_same_direction.all()
        outcomes[gse] = {
            "input_genes": len(d),
            "tested_genes": len(fitted),
            "FDR_lt_005": int((d.Tier == "Tier 1").sum()),
            "nominal_concordant": len(tier2),
            "candidate_rows": int((hubs.gse == gse).sum()),
        }
    pdf = ROOT / "results/figures/Fig3_Degenerative_Specific_Targets.pdf"
    png = ROOT / "results/figures/Fig3_Degenerative_Specific_Targets.png"
    assert pdf.read_bytes().startswith(b"%PDF") and pdf.stat().st_size > 10000
    with Image.open(png) as im:
        assert min(im.info.get("dpi", (0, 0))) > 299
        outcomes["Fig3"] = {"pixels": im.size, "dpi": im.info["dpi"], "pdf_bytes": pdf.stat().st_size}
    outcomes["status"] = "PASS"
    print(json.dumps(outcomes, ensure_ascii=True, indent=2))


if __name__ == "__main__":
    main()
