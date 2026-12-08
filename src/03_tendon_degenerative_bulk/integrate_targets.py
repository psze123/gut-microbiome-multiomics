"""Candidate prioritization across bulk differential expression, external tendon cohorts, and human gutMGene records."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "00_setup"))
from init_env_and_probe import ROOT
import json
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

# Prespecified receptor, redox, matrix, and senescence pathway gene sets.
CORE = {
    "SCFA_receptor_or_HDAC": "FFAR2 FFAR3 HCAR2 HDAC1 HDAC2 HDAC3 HDAC4 HDAC5 HDAC6 HDAC7 HDAC8 HDAC9 HDAC10 HDAC11",
    "indole_receptor": "AHR NR1I2",
    "bile_acid_receptor": "NR1H4 GPBAR1",
    "ferroptosis_redox": "NFE2L2 GPX4 SLC7A11 ACSL4 PTGS2 HMOX1 FTH1 FTL TFRC SLC40A1 NCOA4 AIFM2",
    "chondrogenesis_matrix": "SOX9 RUNX2 MMP13 COL1A1 COL3A1 HIF1A ACAN COL2A1 BMP2 SMAD3 TGFB1",
    "senescence": "CDKN1A CDKN2A TP53 RB1 IL6 CXCL8 SERPINE1 GLB1 LMNB1",
}

def main():
    table = ROOT / "results/tables"
    external = {}
    for cohort in ["GSE26051_all_23_pairs", "GSE26051_shoulder_15_pairs", "GSE298211_shoulder"]:
        d = pd.read_csv(table / f"M3_{cohort}_validation.tsv", sep="\t", na_values="NA").set_index("Symbol")
        assert d.index.is_unique
        external[cohort] = d[["log2_effect", "pvalue", "padj"]].add_prefix(cohort + "_")
    pathways = {}
    for line in (ROOT / "data/raw/annotation/KEGG_2021_Human.gmt").read_text().splitlines():
        name, _, *genes = line.split("\t")
        pathways[name] = set(genes)
    gut = pd.read_csv(ROOT / "data/raw/gutmgene/Microbial metabolite-Host Gene.csv", encoding="gb18030")
    microbes = pd.read_csv(ROOT / "data/raw/gutmgene/Gut Microbe-Host Gene.csv", encoding="gb18030")
    human = gut[gut["human/mouse"].str.lower() == "human"].copy()
    human_microbe = microbes[microbes["human/mouse"].str.lower() == "human"].copy()
    # Map human NCBI Gene IDs to current symbols, retaining original database gene names.
    ann = pd.read_csv(ROOT / "data/raw/annotation/Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol"])
    mapper = ann.drop_duplicates("GeneID").set_index("GeneID").Symbol
    for frame in [human, human_microbe]:
        frame["Symbol"] = pd.to_numeric(frame["Gene ID"], errors="coerce").map(mapper).fillna(frame.Gene)
    human_genes = set(human.Symbol) | set(human_microbe.Symbol)
    core_genes = set(" ".join(CORE.values()).split())
    core_rows = [{"Symbol": g, "category": cat, "evidence": "prespecified_mechanistic_hypothesis_not_experiment"} for cat, genes in CORE.items() for g in genes.split()]
    pd.DataFrame(core_rows).to_csv(table / "M3_prespecified_pathway_annotations.tsv", sep="\t", index=False)
    summary, all_hubs, enrichments = {}, [], []
    for gse in ["GSE180836", "GSE180857"]:
        res = pd.read_csv(table / f"M3_{gse}_degenerative_vs_traumatic_DEGs.tsv", sep="\t", na_values="NA")
        for ex in external.values(): res = res.join(ex, on="Symbol")
        direction_columns = []
        for cohort in external:
            col = cohort + "_same_direction"
            res[col] = (res.log2FoldChange * res[cohort+"_log2_effect"]) > 0
            direction_columns.append(col)
        # Independent shoulder evidence: GSE26051 shoulder subset or GSE298211 shoulder subset.
        res["external_shoulder_same_direction"] = res[direction_columns[1:]].any(axis=1)
        res["external_both_shoulder_same_direction"] = res[direction_columns[1:]].all(axis=1)
        res["external_nominal_support"] = ((res[direction_columns[1]] & (res["GSE26051_shoulder_15_pairs_pvalue"] < .05)) | (res[direction_columns[2]] & (res["GSE298211_shoulder_pvalue"] < .05)))
        res["external_opposite_nominal"] = (((res.log2FoldChange * res["GSE26051_shoulder_15_pairs_log2_effect"] < 0) & (res["GSE26051_shoulder_15_pairs_pvalue"] < .05)) | ((res.log2FoldChange * res["GSE298211_shoulder_log2_effect"] < 0) & (res["GSE298211_shoulder_pvalue"] < .05)))
        res["Tier"] = np.select([res.padj < .05, (res.pvalue < .05) & (res.log2FoldChange.abs() > .5) & res.external_shoulder_same_direction], ["Tier 1", "Tier 2"], default="not_selected")
        res["human_metabolite_gene_evidence"] = res.Symbol.isin(human.Symbol)
        res["human_microbe_gene_evidence"] = res.Symbol.isin(human_microbe.Symbol)
        res["prespecified_pathway"] = res.Symbol.map(lambda x: ";".join(cat for cat, genes in CORE.items() if x in genes.split()))
        res["gse"] = gse
        selected = res[res.Tier != "not_selected"].copy()
        hubs = selected[selected.Symbol.isin(human_genes | core_genes)].copy()
        hubs["evidence_scope"] = np.where(hubs.human_metabolite_gene_evidence, "human_gutMGene_metabolite_gene", np.where(hubs.human_microbe_gene_evidence, "human_gutMGene_microbe_gene", "pathway_hypothesis_only"))
        hubs["metabolites"] = hubs.Symbol.map(human.groupby("Symbol").Metabolite.agg(lambda v: ";".join(sorted(set(v.dropna())))))
        hubs["gutmgene_pmids"] = hubs.Symbol.map(human.groupby("Symbol").PMID.agg(lambda v: ";".join(sorted(set(v.dropna().astype(str))))))
        hubs["not_yet_established"] = "tendon_exposure;microbial_causality;therapeutic_reversal;genetic_colocalization"
        res.to_csv(table / f"M3_{gse}_full_funnel.tsv", sep="\t", index=False, na_rep="NA")
        all_hubs.append(hubs)
        summary[gse] = {"tier1": int((res.Tier == "Tier 1").sum()), "tier2": int((res.Tier == "Tier 2").sum()), "hubs": len(hubs), "hubs_human_metabolite": int(hubs.human_metabolite_gene_evidence.sum()), "hubs_external_nominal_support": int(hubs.external_nominal_support.sum())}
        background = set(res.loc[res.pvalue.notna(), "Symbol"].dropna())
        # ORA uses pre-external-filter nominal signals; both directions, all pathways form one family per tissue.
        for direction, sign in [("up", 1), ("down", -1)]:
            signal = set(res.loc[(res.pvalue < .05) & (res.log2FoldChange*sign > .5), "Symbol"].dropna())
            for name, genes in pathways.items():
                members = genes & background
                if not 10 <= len(members) <= 500: continue
                hit = signal & members
                a,b,c,d = len(hit),len(signal-members),len(members-signal),len(background-signal-members)
                odds,p = fisher_exact([[a,b],[c,d]], alternative="greater")
                enrichments.append({"gse": gse, "direction": direction, "pathway": name, "overlap": a, "set_size": len(members), "signal_size": len(signal), "background_size": len(background), "odds_ratio": odds, "pvalue": p, "genes": ";".join(sorted(hit)), "evidence": "exploratory_ORA_nominal_DEGs"})
    hubs = pd.concat(all_hubs).sort_values(["external_nominal_support", "human_metabolite_gene_evidence", "pvalue"], ascending=[False,False,True])
    hubs.to_csv(table / "M3_dRCT_GREG_hubs.tsv", sep="\t", index=False, na_rep="NA")
    human[human.Symbol.isin(hubs.Symbol)].to_csv(table / "M3_gutMGene_metabolite_gene_evidence.tsv", sep="\t", index=False)
    human_microbe[human_microbe.Symbol.isin(hubs.Symbol)].to_csv(table / "M3_gutMGene_microbe_gene_evidence.tsv", sep="\t", index=False)
    enrichment = pd.DataFrame(enrichments)
    enrichment["padj"] = enrichment.groupby("gse").pvalue.transform(lambda p: multipletests(p, method="fdr_bh")[1])
    enrichment.to_csv(table / "M3_pathway_enrichment.tsv", sep="\t", index=False)
    print(json.dumps(summary, indent=2))
    print(hubs[["gse","Symbol","log2FoldChange","pvalue","padj","Tier","external_nominal_support","evidence_scope"]].to_string(index=False))

if __name__ == "__main__":
    main()
