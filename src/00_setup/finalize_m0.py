"""Compile cohort sample counts, reported plasma metabolite fold changes, and download manifests."""
import sys
import json
import re
import xml.etree.ElementTree as ET
import pandas as pd
from init_env_and_probe import ROOT, LOG, write_tsv


def main():
    ena = json.loads((ROOT / "data/raw/clinical_16s_PRJNA1512149/ena_runs.json").read_text(encoding="utf-8"))
    write_tsv(ena, "data/raw/clinical_16s_PRJNA1512149/ena_run_manifest.tsv")
    unique = {r["sample_accession"]: r for r in ena}
    groups = {prefix: sum(r["sample_alias"].startswith(prefix) for r in unique.values()) for prefix in ["RCT", "Control"]}
    summary = {"ENA": {"runs": len(ena), "samples": len(unique), "groups": groups}}
    samples = [{"dataset": "PRJNA1512149", "group": k, "n": v, "unit": "unique_ENA_sample"} for k, v in groups.items()]
    for gse in ["GSE180836", "GSE180857"]:
        d = pd.read_csv(ROOT / f"data/processed/{gse}_phenotypes.tsv", sep="\t")
        summary[gse] = {"n": len(d), "groups": d.condition.value_counts().to_dict()}
        samples.extend({"dataset": gse, "group": k, "n": v, "unit": "tissue_sample"} for k, v in d.condition.value_counts().items())
    write_tsv(samples, "results/tables/M0_sample_counts.tsv")

    root = ET.parse(ROOT / "data/raw/literature/PMC13574957.xml").getroot()
    paragraph = next("".join(p.itertext()) for p in root.findall(".//p") if "indole-3-acetaldehyde (FC" in "".join(p.itertext()))

    def number(s):
        s = s.strip().replace("−", "-").replace(" ", "")
        return float(s.replace("×10", "e"))

    # Parse reported FC, P, and FDR q tuples directly from the published article text.
    pattern = r"([A-Za-z0-9-]+(?: [A-Za-z]+)*?) \(FC = ([^,]+), P = ([^,]+), FDR q = ([^)]+)\)"
    metabolites = []
    for name, fc, p, q in re.findall(pattern, paragraph):
        name = name.split("including ")[-1].removeprefix("and ")
        name = name.replace(" was also significantly downregulated", "")
        name = name.removeprefix("Kynurenine-pathway intermediate ")
        metabolites.append({
            "metabolite": name,
            "reported_FC_dRCT_vs_control": number(fc),
            "reported_pvalue": number(p),
            "reported_FDR_q": number(q),
            "provenance": "PMC13574957 Results; author-reported values",
            "source_doi": "10.3389/fmicb.2026.1927912",
        })
    write_tsv(metabolites, "results/tables/M0_plasma_metabolites_reported.tsv")
    summary["plasma"] = {"named_metabolites_with_FC_P_q": len(metabolites)}

    for f in (ROOT / "data/raw/gutmgene").glob("*.csv"):
        d = pd.read_csv(f, encoding="gb18030")
        summary[f.stem] = {"rows": len(d), "host_counts": d["human/mouse"].value_counts().to_dict()}
        d.to_csv(ROOT / "data/processed" / ("gutMGene_" + f.stem.replace(" ", "_") + ".tsv"), sep="\t", index=False)

    if LOG.exists():
        records = [json.loads(l) for l in LOG.read_text(encoding="utf-8").splitlines() if l.strip()]
        latest = {r["url"]: r for r in records}
        write_tsv(list(latest.values()), "results/tables/M0_source_status_latest.tsv")

    assets = []
    for p in (ROOT / "data/raw").rglob("*.sha256.json"):
        d = json.loads(p.read_text(encoding="utf-8"))
        d["file"] = str(p.relative_to(ROOT)).removesuffix(".sha256.json")
        assets.append(d)
    if assets:
        write_tsv(assets, "results/tables/M0_download_checksums.tsv")

    summary["python"] = sys.version.split()[0]
    print(json.dumps(summary, ensure_ascii=True, indent=2))


if __name__ == "__main__":
    main()
