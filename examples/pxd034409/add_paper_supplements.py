#!/usr/bin/env python3
"""Add GSEA, STRING PPI, and manuscript-style interpretation figures to a completed SQ output.

The script sends only gene symbols to the public Enrichr and STRING services. It never uploads
abundance values, sample IDs, or clinical metadata.  Gene sets and returned network edges are
saved locally with the analysis output to make the result auditable.
"""
import argparse
import json
import re
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


LIBRARIES = {
    "GO_BP": "GO_Biological_Process_2023",
    "KEGG": "KEGG_2021_Human",
    "Reactome": "Reactome_2022",
}
DEFAULT_CATEGORIES = {
    "炎症": r"inflamm|cytokine|interleukin|TNF|NF.?kappa|acute.phase|wound",
    "细胞外基质（ECM）": r"extracellular matrix|collagen|matrisome|fibrosis|focal adhesion|integrin|proteoglycan",
    "代谢": r"metabol|glycolysis|TCA|citric acid|lipid|fatty acid|mitochond|oxidative phosphorylation",
    "免疫": r"immune|interferon|complement|antigen|leukocyte|lymphocyte|adaptive|innate",
    "细胞周期": r"cell cycle|mitosis|DNA replication|proliferation|cyclin|chromosome",
}
STANDARD_CATEGORIES = {
    **DEFAULT_CATEGORIES,
    "细胞死亡": r"apoptosis|ferroptosis|pyroptosis|necroptosis|cell death",
    "自噬/溶酶体": r"autophag|lysosom",
    "氧化应激": r"oxidative stress|reactive oxygen|antioxid|glutathione",
    "ER应激/蛋白稳态": r"endoplasmic reticulum stress|unfolded protein|protein folding|proteostasis|ubiquitin|proteasom",
    "DNA损伤/修复": r"DNA damage|DNA repair|chromosome",
    "血管生成/缺氧": r"angiogenesis|blood vessel|hypoxia|oxygen",
    "黏附/细胞骨架": r"cell adhesion|focal adhesion|cytoskeleton|actin|intermediate filament",
    "分泌/膜运输": r"secretion|secretory|vesicle|membrane trafficking|Golgi|endoplasmic reticulum",
    "补体/凝血": r"complement|coagulation|platelet|hemostasis",
    "衰老": r"senescence|aging|ageing|telomere",
}


def save_csv(frame, path):
    frame.to_csv(path, index=False)


def fetch_text(url):
    request = Request(url, headers={"User-Agent": "proteomics-sq/1.0"})
    with urlopen(request, timeout=90) as response:
        return response.read().decode("utf-8")


def fetch_enrichr_library(name):
    url = "https://maayanlab.cloud/Enrichr/geneSetLibrary?" + urlencode({"mode": "text", "libraryName": name})
    text = fetch_text(url)
    sets = {}
    for line in text.splitlines():
        fields = line.split("\t")
        if len(fields) < 3:
            continue
        genes = {x.upper() for x in fields[2:] if x and x.strip()}
        if genes:
            sets[fields[0]] = genes
    if not sets:
        raise RuntimeError(f"No gene sets returned for {name}")
    return sets, text


def enrichment_score(values, hits):
    n = len(values); nh = int(np.sum(hits))
    if nh == 0 or nh == n:
        return 0.0, np.zeros(n)
    weights = np.abs(values)
    running = np.cumsum(np.where(hits, weights / weights[hits].sum(), -1.0 / (n - nh)))
    index = int(np.argmax(np.abs(running)))
    return float(running[index]), running


def preranked_gsea(ranking, gene_sets, nperm, rng):
    genes = ranking["gene"].astype(str).tolist()
    values = ranking["rank_score"].to_numpy(dtype=float)
    gene_index = {gene: i for i, gene in enumerate(genes)}
    results = []
    for term, members in gene_sets.items():
        indices = np.array(sorted(gene_index[g] for g in members if g in gene_index), dtype=int)
        if not 10 <= len(indices) <= min(500, len(genes) - 5):
            continue
        hits = np.zeros(len(genes), dtype=bool); hits[indices] = True
        es, _ = enrichment_score(values, hits)
        null = np.empty(nperm)
        for i in range(nperm):
            random_hits = np.zeros(len(genes), dtype=bool)
            random_hits[rng.choice(len(genes), len(indices), replace=False)] = True
            null[i], _ = enrichment_score(values, random_hits)
        same_sign = null[null >= 0] if es >= 0 else null[null < 0]
        denom = np.mean(np.abs(same_sign)) if len(same_sign) else np.mean(np.abs(null))
        nes = es / denom if denom else np.nan
        pvalue = (np.sum(null >= es) + 1) / (len(null) + 1) if es >= 0 else (np.sum(null <= es) + 1) / (len(null) + 1)
        leading = [genes[i] for i in np.where(hits & (np.arange(len(genes)) <= np.argmax(np.abs(enrichment_score(values, hits)[1]))))[0]]
        results.append({"term": term, "set_size_measured": len(indices), "ES": es, "NES": nes,
                        "p_value": pvalue, "leading_edge_genes": ";".join(leading)})
    out = pd.DataFrame(results)
    if out.empty:
        return out
    out["fdr_bh"] = multipletests(out["p_value"], method="fdr_bh")[1]
    out["direction"] = np.where(out["NES"] >= 0, "higher_in_case", "lower_in_case")
    return out.sort_values(["fdr_bh", "p_value"]).reset_index(drop=True)


def plot_gsea_curves(ranking, gene_sets, gsea, output):
    selected = []
    for direction in ["higher_in_case", "lower_in_case"]:
        subset = gsea[gsea.direction.eq(direction)]
        if not subset.empty:
            selected.append(subset.sort_values(["fdr_bh", "p_value"]).iloc[0])
    if not selected:
        plt.figure(figsize=(10, 4)); plt.text(.5, .5, "No GSEA gene sets available", ha="center"); plt.axis("off")
        plt.savefig(output, dpi=180); plt.close(); return
    fig, axes = plt.subplots(1, len(selected), figsize=(8 * len(selected), 5), squeeze=False)
    genes = ranking.gene.astype(str).tolist(); values = ranking.rank_score.to_numpy(float)
    for ax, row in zip(axes[0], selected):
        members = gene_sets[row.library][row.term]
        hits = np.array([g in members for g in genes])
        _, running = enrichment_score(values, hits)
        ax.plot(np.arange(1, len(genes) + 1), running, color="#C00000" if row.NES >= 0 else "#4472C4", lw=2)
        ax.axhline(0, color="#555", lw=.8); ax.set_xlabel("Proteins ranked from higher to lower in case")
        ax.set_ylabel("Running enrichment score")
        ax.set_title(f"{row.library}: {str(row.term)[:55]}\nNES={row.NES:.2f}, FDR={row.fdr_bh:.3g}")
    fig.tight_layout(); fig.savefig(output, dpi=180); plt.close(fig)


def fetch_string(genes):
    url = "https://string-db.org/api/tsv/network?" + urlencode({"identifiers": "\r".join(genes), "species": 9606, "required_score": 400})
    text = fetch_text(url)
    frame = pd.read_csv(pd.io.common.StringIO(text), sep="\t")
    return frame, text


def plot_ppi(edges, output):
    if edges.empty or not {"preferredName_A", "preferredName_B"}.issubset(edges.columns):
        plt.figure(figsize=(10, 6)); plt.text(.5, .5, "STRING returned no interactions at the chosen confidence threshold", ha="center", wrap=True); plt.axis("off")
        plt.savefig(output, dpi=180); plt.close(); return
    # Keep the complete STRING edge list in the CSV, but show only high-confidence
    # edges in the manuscript figure so hubs and modules remain readable.
    shown = edges[edges["score"].astype(float).ge(.70)].copy()
    if shown.empty:
        shown = edges.nlargest(min(20, len(edges)), "score").copy()
    degrees = pd.concat([shown.preferredName_A, shown.preferredName_B]).value_counts()
    nodes = degrees.index.tolist(); theta = np.linspace(0, 2 * np.pi, len(nodes), endpoint=False)
    positions = {node: (np.cos(t), np.sin(t)) for node, t in zip(nodes, theta)}
    plt.figure(figsize=(11, 10)); ax = plt.gca()
    for row in shown.itertuples():
        x1, y1 = positions[row.preferredName_A]; x2, y2 = positions[row.preferredName_B]
        score = float(getattr(row, "score", .4)); ax.plot([x1, x2], [y1, y2], color="#9E9E9E", alpha=.25 + .55 * score, lw=.5 + 2 * score)
    x = [positions[n][0] for n in nodes]; y = [positions[n][1] for n in nodes]
    sizes = [110 + 120 * degrees[n] for n in nodes]
    ax.scatter(x, y, s=sizes, c="#70AD47", edgecolors="white", linewidths=1.2, zorder=3)
    for n in nodes: ax.text(positions[n][0], positions[n][1], n, ha="center", va="center", fontsize=8, zorder=4)
    ax.set_title("STRING PPI network: strict differential proteins\nDisplayed edges: high-confidence combined score ≥ 0.70")
    ax.set_axis_off(); plt.tight_layout(); plt.savefig(output, dpi=180); plt.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, help="Completed SQ output folder")
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--biology-focus", action="append", choices=sorted(STANDARD_CATEGORIES), default=[],
                        help="Repeatable standard biological-process focus; defaults to five broad categories.")
    parser.add_argument("--all-standard-biology-focus", action="store_true",
                        help="Report all standard biological-process categories, not only the default five.")
    parser.add_argument("--custom-biology-focus", action="append", default=[], metavar="NAME=REGEX",
                        help="Repeatable custom category, for example '铁死亡=ferroptosis|GPX4|ACSL4'.")
    args = parser.parse_args()
    out = Path(args.out); tables = out / "tables"; figures = out / "figures"; tables.mkdir(exist_ok=True); figures.mkdir(exist_ok=True)
    tested = pd.read_csv(tables / "all_tested_proteins.csv")
    strict = pd.read_csv(tables / "strict_differential_proteins.csv")
    ranking = tested.loc[tested.gene.fillna("").ne("")].copy().sort_values("rank_score", ascending=False).drop_duplicates("gene")
    rng = np.random.default_rng(20260831)
    frames, libraries = [], {}
    for label, library_name in LIBRARIES.items():
        gene_sets, raw = fetch_enrichr_library(library_name); libraries[label] = gene_sets
        (tables / f"gsea_{label}_genesets.tsv").write_text(raw, encoding="utf-8")
        result = preranked_gsea(ranking, gene_sets, args.permutations, rng)
        if not result.empty:
            result["library"] = label; frames.append(result)
        save_csv(result, tables / f"gsea_{label}.csv")
    gsea = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    if not gsea.empty:
        gsea["fdr_bh_global"] = multipletests(gsea.p_value, method="fdr_bh")[1]
    save_csv(gsea, tables / "gsea_all_results.csv")
    plot_gsea_curves(ranking, libraries, gsea, figures / "25_classical_preranked_gsea.png")

    genes = strict.gene.fillna("").astype(str); genes = sorted(set(genes[genes.ne("")]))
    edges, raw_edges = fetch_string(genes)
    (tables / "string_ppi_raw.tsv").write_text(raw_edges, encoding="utf-8")
    save_csv(edges, tables / "string_ppi_edges.csv")
    plot_ppi(edges, figures / "26_string_ppi_network.png")

    categories = dict(STANDARD_CATEGORIES if args.all_standard_biology_focus else DEFAULT_CATEGORIES)
    if args.biology_focus:
        categories = {name: STANDARD_CATEGORIES[name] for name in args.biology_focus}
    for item in args.custom_biology_focus:
        if "=" not in item:
            raise ValueError("Each --custom-biology-focus must use NAME=REGEX")
        name, pattern = item.split("=", 1)
        if not name.strip() or not pattern.strip():
            raise ValueError("Custom biological-process names and patterns cannot be empty")
        categories[name.strip()] = pattern.strip()
    ora = []
    for direction, filename in [("higher_in_case", "higher"), ("lower_in_case", "lower")]:
        for prefix in ["go_bp", "go_mf", "go_cc", "kegg", "reactome"]:
            path = tables / f"{prefix}_{filename}.csv"
            if path.exists():
                tab = pd.read_csv(path)
                if "name" in tab: ora.extend((direction, str(x), "ORA") for x in tab.name.dropna())
    rows = []
    for category, pattern in categories.items():
        evidence = [(direction, term, method) for direction, term, method in ora if re.search(pattern, term, re.I)]
        if not gsea.empty:
            evidence += [(row.direction, row.term, "GSEA") for row in gsea.itertuples() if row.fdr_bh_global < .25 and re.search(pattern, row.term, re.I)]
        directions = sorted(set(x[0] for x in evidence))
        text = ("检测到 " + "；".join(f"{d}: {t} ({m})" for d, t, m in evidence[:5])) if evidence else "当前严格ORA与GSEA均未见符合该主题的显著条目；不应据此断言该过程不存在。"
        rows.append({"biological_process": category, "support_direction": ";".join(directions) or "no_supported_signal", "evidence_count": len(evidence), "interpretation": text})
    summary = pd.DataFrame(rows); save_csv(summary, tables / "biological_process_summary.csv")
    labels = {"炎症": "Inflammation", "细胞外基质（ECM）": "ECM", "代谢": "Metabolism", "免疫": "Immunity", "细胞周期": "Cell cycle"}
    plt.figure(figsize=(10, 5)); colors = ["#70AD47" if n else "#BFBFBF" for n in summary.evidence_count]
    display_labels = summary.biological_process.map(labels).fillna(summary.biological_process)
    bars = plt.bar(display_labels, summary.evidence_count, color=colors); plt.ylabel("Supporting enriched terms"); plt.title("Biological-process evidence summary (ORA + GSEA)")
    plt.xticks(rotation=20, ha="right"); plt.bar_label(bars); plt.tight_layout(); plt.savefig(figures / "27_biological_process_summary.png", dpi=180); plt.close()

    candidate = pd.read_csv(tables / "candidate_validation_priorities.csv")
    top = candidate.head(8).gene.dropna().astype(str).tolist() if not candidate.empty else strict.head(8).gene.dropna().astype(str).tolist()
    matrix = pd.read_csv(tables / "all_tested_proteins.csv").query("gene in @top").copy()
    save_csv(matrix, tables / "candidate_proteins_for_validation.csv")
    plt.figure(figsize=(10, max(4, .55 * len(matrix)))); values = matrix.set_index("gene")[["mean_log2_case", "mean_log2_control"]]
    values.plot.barh(ax=plt.gca(), color=["#C00000", "#4472C4"]); plt.xlabel("Mean log2 abundance"); plt.ylabel(""); plt.title("Candidate proteins for orthogonal validation")
    plt.tight_layout(); plt.savefig(figures / "28_candidate_validation_means.png", dpi=180); plt.close()

    pathways = gsea.sort_values("fdr_bh_global").head(10) if not gsea.empty else pd.DataFrame()
    pathway_rows = []
    for row in pathways.itertuples():
        for gene in str(row.leading_edge_genes).split(";"):
            if gene:
                pathway_rows.append({"pathway": row.term, "library": row.library, "direction": row.direction, "gene": gene, "NES": row.NES, "fdr_bh_global": row.fdr_bh_global})
    mapping = pd.DataFrame(pathway_rows); save_csv(mapping, tables / "key_pathway_protein_map.csv")
    if mapping.empty:
        plt.figure(figsize=(10, 5)); plt.text(.5, .5, "No leading-edge mapping available", ha="center"); plt.axis("off")
    else:
        display = mapping.groupby("pathway").gene.apply(lambda x: ", ".join(x.head(8))).reset_index()
        plt.figure(figsize=(12, max(5, .6 * len(display)))); plt.axis("off")
        plt.table(cellText=display.values, colLabels=["Key pathway", "Leading-edge proteins (up to 8)"], loc="center", cellLoc="left", colWidths=[.45, .55])
        plt.title("Key pathway–protein correspondence (GSEA leading edge)", pad=20); plt.tight_layout()
    plt.savefig(figures / "29_key_pathway_protein_map.png", dpi=180, bbox_inches="tight"); plt.close()
    additions = pd.DataFrame([
        ("25_classical_preranked_gsea.png", "GSEA", "Permutation-based preranked GSEA curves; gene sets are cached in tables."),
        ("26_string_ppi_network.png", "PPI", "STRING network of strict differential proteins; edges are database associations, not direct proof of interaction in this sample."),
        ("27_biological_process_summary.png", "Interpretation", "Evidence count by user-selected biological-process categories."),
        ("28_candidate_validation_means.png", "Validation", "Case/control mean abundance of candidates selected for orthogonal validation."),
        ("29_key_pathway_protein_map.png", "Interpretation", "GSEA leading-edge proteins connecting key pathways to measured proteins."),
    ], columns=["file", "module", "scope"])
    manifest_path = out / "figure_manifest.csv"
    if manifest_path.exists():
        manifest = pd.read_csv(manifest_path)
        manifest = pd.concat([manifest[~manifest.file.isin(additions.file)], additions], ignore_index=True)
    else:
        manifest = additions
    if "how_to_read" not in manifest:
        manifest["how_to_read"] = "See supplementary report."
    save_csv(manifest, manifest_path)
    rows_html = "".join(f"<tr><td>{r.biological_process}</td><td>{r.support_direction}</td><td>{r.evidence_count}</td><td>{r.interpretation}</td></tr>" for r in summary.itertuples())
    (out / "supplementary_interpretation.html").write_text(f"""<!doctype html><meta charset='utf-8'><title>蛋白组学补充分析</title><style>body{{font-family:Arial,'Microsoft YaHei';max-width:1100px;margin:36px auto;line-height:1.7}}img{{max-width:100%}}table{{border-collapse:collapse;width:100%}}td,th{{padding:8px;border:1px solid #ddd;text-align:left;vertical-align:top}}th{{background:#f3f3f3}}.note{{background:#fff3cd;padding:12px}}</style><h1>蛋白组学补充分析：GSEA、PPI与生物学解释</h1><p class='note'>GSEA为 preranked、基因集置换的分析；NES正值表示在病例组较高端富集，负值表示在病例组较低端富集。PPI来自STRING已知/预测关联，不能证明本样本中发生直接物理互作。</p><h2>五类生物学过程总结</h2><table><tr><th>过程</th><th>支持方向</th><th>证据条目数</th><th>可作出的解释</th></tr>{rows_html}</table><h2>补充图</h2><h3>经典 preranked GSEA</h3><img src='figures/25_classical_preranked_gsea.png'><h3>STRING PPI 网络</h3><img src='figures/26_string_ppi_network.png'><h3>生物学过程总结</h3><img src='figures/27_biological_process_summary.png'><h3>候选蛋白验证</h3><img src='figures/28_candidate_validation_means.png'><h3>关键通路—蛋白对应</h3><img src='figures/29_key_pathway_protein_map.png'></html>""", encoding="utf-8")
    main_report = out / "report.html"
    marker = "<!-- SQ_SUPPLEMENTARY_ANALYSIS -->"
    if main_report.exists():
        original = main_report.read_text(encoding="utf-8")
        if marker in original:
            original = original.split(marker)[0]
        integrated = f"""{marker}<h2>十、补充分析：GSEA、PPI与生物学过程解释</h2><p><b>GSEA：</b>本模块使用全蛋白排序和基因集置换。NES正值表示通路成员偏向病例组较高端，负值表示偏向较低端。<b>PPI：</b>STRING边表示数据库中的已知或预测关联，不能证明本样本中发生直接互作。</p><h3>生物学过程总结</h3><table><tr><th>过程</th><th>支持方向</th><th>证据条目数</th><th>解释</th></tr>{rows_html}</table><p>默认展示五类过程；分析者也可选择全部标准过程，或按研究问题提供自定义关键词。未出现显著条目只表示当前数据未提供足够支持，不等于该过程不存在。</p><h3>经典 preranked GSEA</h3><img src='figures/25_classical_preranked_gsea.png'><h3>STRING PPI 网络</h3><img src='figures/26_string_ppi_network.png'><h3>候选蛋白验证展示</h3><img src='figures/28_candidate_validation_means.png'><h3>关键通路—蛋白对应</h3><img src='figures/29_key_pathway_protein_map.png'>"""
        main_report.write_text(original + integrated, encoding="utf-8")
    print(f"Supplement complete: {out}")


if __name__ == "__main__":
    main()
