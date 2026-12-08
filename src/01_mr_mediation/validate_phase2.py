"""Validate MR, mediation, and colocalization tables against statsmodels WLS and ABF benchmarks."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from PIL import Image
from mr_statistics import mr, coloc, log_abf

ROOT = Path(__file__).resolve().parents[2]
T = ROOT / "results/tables"
OUT = ROOT / "data/processed/m1"


def main():
    checks = {}
    tables = {}
    for name in [
        "M1_MR_discovery_screen",
        "M1_MR_full_sensitivity",
        "M1_mediation_results",
        "M3_coloc_results",
        "M1_reverse_MR",
        "M1_IL10_cis_MR",
        "M1_leave_one_out",
    ]:
        path = T / (name + ".tsv")
        d = pd.read_csv(path, sep="\t")
        tables[name] = d
        checks[name] = {"rows": len(d), "columns": len(d.columns), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    full = tables["M1_MR_full_sensitivity"]
    assert full.accession.is_unique
    assert 20 <= len(full) <= 40
    for d, pcols in [
        (full, ["p", "p_fixed", "FDR", "egger_p", "egger_intercept_p", "median_p"]),
        (tables["M1_mediation_results"], ["step1_p", "step2_p", "indirect_p", "indirect_FDR"]),
    ]:
        for col in pcols:
            if col in d:
                assert d[col].dropna().between(0, 1).all(), col
    tier2 = full[full.tier.eq("Tier 2")]
    assert (tier2.p < 0.05).all() and (tier2.egger_intercept_p > 0.05).all()
    assert (np.sign(tier2.beta) == np.sign(tier2.egger_beta)).all() and (np.sign(tier2.beta) == np.sign(tier2.median_beta)).all()
    c = tables["M3_coloc_results"]
    c = c[c.status.eq("estimated")]
    assert np.allclose(c[[f"PP.H{i}" for i in range(5)]].sum(axis=1), 1, atol=1e-10)
    if OUT.exists():
        # Independent WLS numerical benchmark when processed instrument slices are cached locally.
        candidate = full[(full.nsnp >= 3) & full.status.eq("estimated")].sort_values("nsnp", ascending=False).iloc[0]
        inst_path = OUT / (candidate.accession + "_mr_instruments.tsv")
        if inst_path.exists():
            d = pd.read_csv(inst_path, sep="\t")
            r = mr(d.beta, d.se, d.by, d.sy, bootstrap=0)
            fit = sm.WLS(d.by.to_numpy(), d.beta.to_numpy()[:, None], weights=1 / d.sy.to_numpy() ** 2).fit()
            sign = np.sign(d.beta.to_numpy())
            X = sm.add_constant(np.abs(d.beta.to_numpy()))
            eg = sm.WLS(d.by.to_numpy() * sign, X, weights=1 / d.sy.to_numpy() ** 2).fit()
            assert np.allclose([r["beta"], r["egger_intercept"], r["egger_beta"]], [fit.params[0], *eg.params], rtol=1e-10, atol=1e-12)
            wls_fixed_se = float(np.sqrt(fit.normalized_cov_params[0, 0]))
            wls_random_se = wls_fixed_se * np.sqrt(max(1.0, float(fit.scale)))
            egger_se = np.sqrt(np.diag(eg.normalized_cov_params) * max(1.0, float(eg.scale)))
            assert np.allclose(
                [r["se_fixed"], r["se_random"], r["egger_intercept_se"], r["egger_se"]],
                [wls_fixed_se, wls_random_se, *egger_se],
                rtol=1e-10,
                atol=1e-12,
            )
            checks["MR_WLS_benchmark"] = {"source": candidate.accession, "nsnp": len(d)}
        coloc_path = OUT / "QTD000356_IL10_coloc_joined.parquet"
        if coloc_path.exists():
            q = pd.read_parquet(coloc_path).sort_values("pos").head(30)
            a = np.exp(log_abf(q.beta, q.se, 0.15))
            b = np.exp(log_abf(q.gwas_beta, q.gwas_se, 0.2))
            raw = np.array([1, 1e-4 * a.sum(), 1e-4 * b.sum(), 1e-8 * sum(a[i] * b[j] for i in range(len(a)) for j in range(len(b)) if i != j), 1e-5 * np.sum(a * b)])
            expected = raw / raw.sum()
            observed = coloc(q.beta, q.se, q.gwas_beta, q.gwas_se)
            actual = np.array([observed[f"PP.H{i}"] for i in range(5)])
            assert np.allclose(actual, expected, rtol=1e-10, atol=1e-12)
            checks["coloc_ABF_benchmark"] = {"nsnps": len(q), "max_abs_difference": float(np.max(abs(actual - expected)))}
    fig = ROOT / "results/figures/Fig1_MR_Mediation_Coloc"
    with Image.open(fig.with_suffix(".png")) as im:
        dpi = im.info.get("dpi")
        assert dpi and min(dpi) > 299
        checks["figure"] = {"png_pixels": list(im.size), "png_dpi": list(dpi), "pdf_bytes": fig.with_suffix(".pdf").stat().st_size}
    checks["status"] = "PASS"
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()
