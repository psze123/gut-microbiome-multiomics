"""Export GWAS source manifest and print summary statistics for MR, mediation, and colocalization."""
import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
T = ROOT / "results/tables"
OUT = ROOT / "data/processed/m1"


def main():
    mr = pd.read_csv(T / "M1_MR_full_sensitivity.tsv", sep="\t")
    screen = pd.read_csv(T / "M1_MR_discovery_screen.tsv", sep="\t")
    med = pd.read_csv(T / "M1_mediation_results.tsv", sep="\t")
    coloc = pd.read_csv(T / "M3_coloc_results.tsv", sep="\t")
    rev = pd.read_csv(T / "M1_reverse_MR.tsv", sep="\t")

    if OUT.exists():
        sources = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(OUT.glob("GCST*.checkpoint.json"))]
        if sources:
            pd.DataFrame(sources).to_csv(T / "M1_source_manifest.tsv", sep="\t", index=False)

    est_coloc = coloc[coloc.status.eq("estimated")]
    summary = {
        "stage1_screen_total": len(screen),
        "stage1_screen_estimated": int(screen.status.eq("estimated").sum()),
        "stage2_forward_mr_traits": len(mr),
        "stage2_forward_fdr_lt_005": int(mr.FDR.lt(0.05).sum()),
        "stage2_forward_nominal_concordant": int(mr.tier.eq("Tier 2").sum()),
        "reverse_mr_estimated": int(rev.status.eq("estimated").sum()),
        "reverse_mr_fdr_lt_005": int(rev.FDR.lt(0.05).sum()),
        "mediation_paths": len(med),
        "mediation_min_p": float(med.indirect_p.min()),
        "coloc_estimable_windows": len(est_coloc),
        "coloc_max_pp_h4": float(est_coloc["PP.H4"].max()) if len(est_coloc) else None,
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
