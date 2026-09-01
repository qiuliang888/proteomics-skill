#!/usr/bin/env python3
"""Build a question-led Chinese report for PXD034409 distant metastasis vs primary."""

import ast
import html
import re
from pathlib import Path

import pandas as pd


ROOT = Path("PXD034409_analysis/distant_vs_primary")
TABLES = ROOT / "tables"


def read_terms(direction):
    frames = []
    for prefix in ("go_bp", "go_mf", "go_cc", "kegg", "reactome"):
        frame = pd.read_csv(TABLES / f"{prefix}_{direction}.csv")
        if "p_value" in frame and frame["p_value"].notna().any():
            frames.append(frame)
    return pd.concat(frames, ignore_index=True).sort_values("p_value") if frames else pd.DataFrame()


def term_hits(row, ordered_genes, gene_stats):
    """Decode g:Profiler's query-position evidence into symbols and their statistics."""
    try:
        evidence = ast.literal_eval(row.intersections)
    except (SyntaxError, ValueError):
        evidence = []
    hits = []
    for gene, annotations in zip(ordered_genes, evidence):
        # g:Profiler encodes evidence codes (IDA/IEA/TAS …), not database names,
        # for genes that belong to this specific returned term.
        if annotations:
            stat = gene_stats.get(gene)
            if stat:
                hits.append(f"{gene} ({stat[0]:+.2f}, FDR {stat[1]:.3g})")
            else:
                hits.append(gene)
    return "; ".join(hits) or "未能从注释响应解析命中基因"


def theme(name):
    text = name.lower()
    if any(x in text for x in ("extracellular", "matrix", "collagen", "integrin", "proteoglycan", "adhesion")):
        return "ECM/胶原/黏附"
    if any(x in text for x in ("endoplasmic", "organelle", "membrane")):
        return "内质网/细胞器膜"
    return "其他"


def protein_process(gene):
    """Concise, deliberately broad protein-process labels for reader-facing tables."""
    gene = str(gene).upper()
    if gene.startswith("COL") or gene in {"BGN", "DPT", "LUM", "OGN", "PRELP", "TNC", "FBLN1", "FBN1"}:
        return "细胞外基质/胶原组织"
    if gene.startswith("KRT") or gene in {"CALML5", "SFN", "LGALS7", "DSC1", "JUP"}:
        return "上皮分化/细胞连接"
    if gene.startswith(("RPL", "RPS")) or gene in {"HEATR3"}:
        return "核糖体生成/蛋白翻译"
    if gene.startswith("CCT"):
        return "蛋白折叠/伴侣蛋白"
    if gene in {"ERMP1", "RRBP1", "LRRC59", "ATP2A2", "EMC1", "DAD1", "TMBIM1", "TMCO1"}:
        return "内质网稳态/蛋白加工"
    if gene in {"LPCAT1", "SACM1L", "NAMPT", "POR", "NSDHL", "SLC2A1"}:
        return "脂质或能量代谢"
    if gene.startswith(("SPT", "ADD")) or gene in {"MYH10", "FLOT2"}:
        return "细胞骨架/膜结构"
    if gene == "SEPTIN9":
        return "细胞骨架/细胞分裂"
    if gene == "USP9X":
        return "泛素化/蛋白稳态"
    if gene == "MTOR":
        return "营养感应/细胞生长"
    if gene == "TRAP1":
        return "线粒体蛋白稳态"
    if gene == "RAB3GAP2":
        return "膜转运/囊泡调控"
    if gene.startswith("RBM"):
        return "RNA 结合与应激反应"
    if gene.startswith(("H2A", "H2B", "H3", "H4")):
        return "染色质/核小体"
    return "功能待进一步注释"


def html_table(frame, columns, formatters=None):
    frame = frame.loc[:, columns].copy()
    return frame.to_html(index=False, escape=False, border=0, classes="data", formatters=formatters or {})


def main():
    summary = pd.read_csv(TABLES / "analysis_summary.csv").iloc[0]
    all_tested = pd.read_csv(TABLES / "all_tested_proteins.csv")
    higher = pd.read_csv(TABLES / "strict_higher.csv")
    lower = pd.read_csv(TABLES / "strict_lower.csv")
    qc = pd.read_csv(TABLES / "sample_qc.csv")
    gene_stats = {
        str(row.gene): (row.log2FC_case_vs_control, row.fdr_bh)
        for row in all_tested.itertuples() if pd.notna(row.gene) and str(row.gene)
    }
    terms = pd.concat([read_terms("higher").assign(direction="远处转移升高"),
                       read_terms("lower").assign(direction="远处转移降低")], ignore_index=True)
    ordered = {
        "远处转移升高": sorted(set(higher.gene.dropna().astype(str)) - {""}),
        "远处转移降低": sorted(set(lower.gene.dropna().astype(str)) - {""}),
    }
    terms["主题归类"] = terms.name.map(theme)
    terms["命中蛋白（log2FC, FDR）"] = terms.apply(
        lambda row: term_hits(row, ordered[row.direction], gene_stats), axis=1)
    terms["FDR"] = terms.p_value
    terms = terms.rename(columns={"source": "数据库", "name": "通路/术语", "intersection_size": "命中数", "direction": "变化方向"})
    topic_paths = pd.read_csv(TABLES / "selected_topic_pathways.csv")
    topic_proteins = pd.read_csv(TABLES / "selected_topic_proteins.csv")

    def protein_table(frame, n=15):
        result = frame.head(n).copy()
        result["倍数"] = 2 ** result.log2FC_case_vs_control
        result["主要生物过程"] = result.gene.map(protein_process)
        result = result.rename(columns={"gene": "蛋白", "log2FC_case_vs_control": "log2FC", "fdr_bh": "FDR", "case_observed": "远处转移有值样本", "control_observed": "原发有值样本"})
        return html_table(result, ["蛋白", "主要生物过程", "log2FC", "倍数", "FDR", "远处转移有值样本", "原发有值样本"],
                          {"log2FC": lambda x: f"{x:+.2f}", "倍数": lambda x: f"{x:.2f}", "FDR": lambda x: f"{x:.3g}"})

    full_terms = html_table(terms, ["变化方向", "主题归类", "数据库", "通路/术语", "FDR", "命中数", "命中蛋白（log2FC, FDR）"],
                            {"FDR": lambda x: f"{x:.3g}"})
    topic_paths = topic_paths.rename(columns={"enrichment_layer": "证据层", "matched_modules": "匹配专题", "source": "数据库", "name": "通路/术语", "p_value": "FDR", "intersection_size": "命中数"})
    topic_table = html_table(topic_paths, ["证据层", "匹配专题", "数据库", "通路/术语", "FDR", "命中数"], {"FDR": lambda x: f"{x:.3g}"})
    topic_proteins = topic_proteins.rename(columns={"gene": "蛋白", "log2FC_case_vs_control": "log2FC", "fdr_bh": "FDR", "matched_modules": "匹配专题"})
    topic_protein_table = html_table(topic_proteins, ["蛋白", "log2FC", "FDR", "匹配专题"], {"log2FC": lambda x: f"{x:+.2f}", "FDR": lambda x: f"{x:.3g}"})
    high_missing = qc.loc[qc.missing_percent > 30, ["sample", "missing_percent"]]
    high_missing_text = "、".join(f"{x.sample} ({x.missing_percent:.1f}%)" for x in high_missing.itertuples()) or "无"
    theme_rows = "".join(
        f"<tr><td>{html.escape(topic)}</td><td>{len(block)}</td><td>{html.escape('；'.join(block['通路/术语'].head(4)))}</td></tr>"
        for topic, block in terms.groupby("主题归类", sort=False)
    )
    readable = f"""<!doctype html><html lang='zh-CN'><meta charset='utf-8'>
<title>PXD034409 远处转移 vs 原发：可读版蛋白组学报告</title>
<style>body{{font-family:-apple-system,'PingFang SC','Microsoft YaHei',Arial;color:#172033;background:#eef3f8;line-height:1.7;margin:0}}main{{max-width:1180px;margin:25px auto;background:white;padding:42px 50px}}h1{{margin:0;color:#173b63}}h2{{border-bottom:2px solid #2563a6;padding-bottom:6px;margin-top:38px}}h3{{color:#173b63}}.cards{{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin:22px 0}}.card{{background:#f5f8fb;padding:14px;border:1px solid #d9e1ea}}.n{{font-size:27px;font-weight:bold;color:#2563a6}}.call{{border-left:5px solid #d94841;background:#fff1f0;padding:14px;margin:18px 0}}.good{{border-color:#18794e;background:#eefaf4}}.figs{{display:grid;grid-template-columns:1fr 1fr;gap:18px}}.figs img,.one img,.technical-annex img{{width:100%;max-width:100%}}table.data,.technical-annex table{{border-collapse:collapse;width:100%;font-size:12px;display:block;overflow:auto;max-height:600px}}th{{position:sticky;top:0;background:#173b63;color:white}}td,th{{padding:6px 8px;border-bottom:1px solid #dde3ea;text-align:left;white-space:nowrap}}tr:nth-child(even){{background:#f7fafc}}.small{{color:#657080;font-size:13px}}code{{background:#f2f2f2;padding:2px 5px}}.technical-annex{{border-top:5px solid #173b63;margin-top:42px;padding-top:20px}}</style>
<body><main>
<h1>PXD034409 蛋白组学分析报告</h1>
<p class='small'>人类 FFPE 全蛋白组 · DIA 定量 · 远处器官转移（19例）vs 原发（21例） · 默认科学问题：<b>黑色素瘤进展至远处器官转移时，哪些蛋白和功能模块发生关联性改变？</b></p>
<div class='cards'><div class='card'><div class='n'>{int(summary.strict_total)}</div>严格差异蛋白</div><div class='card'><div class='n'>{int(summary.strict_higher)}</div>远处转移升高</div><div class='card'><div class='n'>{int(summary.strict_lower)}</div>远处转移降低</div><div class='card'><div class='n'>{len(terms)}</div>全部严格富集条目</div></div>
<div class='call'><b>一句话读懂：</b>远处转移灶相对原发灶的严格差异蛋白中，升高端主要提示内质网/细胞器膜相关成分；降低端集中于细胞外基质、胶原装配、ECM 蛋白聚糖和细胞黏附。这个结果提示肿瘤进展伴随蛋白丰度重塑，但不能单独证明任何通路被“激活”或某蛋白驱动转移。</div>
<h2>1. 先明确问题、设计和证据边界</h2>
<ul><li><b>研究问题：</b>远处器官转移相对于原发灶，ECM/胶原、免疫炎症、代谢/膜系统和细胞周期有何蛋白层变化？</li><li><b>统计：</b>正值丰度取 log2；Welch 非配对检验；BH FDR&lt;0.05 且 |log2FC|≥1 定义为严格差异。每组至少约70%样本有定量值后才进入检验（共 {int(summary.tested_proteins)} 个蛋白）。</li><li><b>样本提醒：</b>{high_missing_text} 缺失率偏高，应在独立队列重点复核。</li><li><b>ORA：</b>严格差异蛋白在某注释集合中出现得更多；它不等于该通路已被直接测量，更不能说明因果。</li></ul>
<div class='figs'><img src='figures/07_pca.png'><img src='figures/09_volcano_strict.png'></div>
<h2>2. 最值得先看的蛋白</h2>
<p>log2FC&gt;0 表示远处转移更高；倍数是远处转移/原发。下表保留各方向统计证据靠前的15个蛋白，完整名单见 <code>tables/strict_higher.csv</code> 和 <code>tables/strict_lower.csv</code>。</p>
<h3>远处转移升高</h3>{protein_table(higher)}
<h3>远处转移降低</h3>{protein_table(lower)}
<h2>3. 按生物学主题归类</h2>
<table class='data'><thead><tr><th>主题</th><th>严格条目数</th><th>代表术语</th></tr></thead><tbody>{theme_rows}</tbody></table>
<div class='good call'><b>重复术语：</b>GO、KEGG 和 Reactome 可从不同角度描述同一批蛋白；“extracellular matrix”“collagen trimer”“ECM proteoglycans”等共同支持 ECM/胶原相关蛋白在远处转移组降低。</div>
<div class='figs'><img src='figures/15_enrichment_all_databases.png'><img src='figures/12_top50_heatmap.png'></div>
<h2>4. 专题通路与专题蛋白</h2>
<p>专题模块匹配 <b>{len(topic_paths)}</b> 条通路和 <b>{len(topic_proteins)}</b> 个蛋白。<code>higher/lower</code> 表示严格差异富集，<code>ranked_higher/ranked_lower</code> 表示探索性排名前缀结果，二者属于不同证据等级。</p>{topic_table}
<h3>专题匹配蛋白</h3>{topic_protein_table}
<h2>5. 全部严格富集条目及其命中蛋白</h2>
<p>这里不做 Top-N 截断。每个“命中蛋白”后括号依次为 <code>log2FC, FDR</code>；蛋白列可直接回答“这个通路究竟由哪些差异蛋白支撑”。</p>{full_terms}
<h2>6. 验证建议</h2>
<ul><li><b>ECM/胶原主线：</b>优先从 COL6A2、COL6A3 等严格降低蛋白及其对应的胶原/ECM条目入手；在组织中需要 IHC/IF 确认空间位置，再以 Western blot 或 PRM 复测。</li><li><b>膜系统主线：</b>可从 CCT2、SPTB、ERMP1、LPCAT1 等升高蛋白回看内质网/细胞器膜条目；它们是候选，不是已证实转移驱动因子。</li><li><b>免疫、代谢与细胞周期：</b>本次严格 ORA 没有形成与 ECM 同等强的独立信号；排名前缀结果只能作为探索趋势，建议结合用户关心的特定蛋白或独立队列进一步核实。</li><li><b>组织组成：</b>FFPE 整块组织的蛋白丰度同时会受肿瘤、间质、免疫和血液成分比例影响；不能从这里直接推断某类细胞增加或减少。</li></ul>
<h2>7. 技术附录</h2>
"""
    technical_path = ROOT / "report_technical_original.html"
    current_report = ROOT / "report.html"
    if not technical_path.exists():
        technical_path.write_text(current_report.read_text(encoding="utf-8"), encoding="utf-8")
    technical = technical_path.read_text(encoding="utf-8")
    match = re.search(r"<body[^>]*>(.*)</body>", technical, flags=re.I | re.S)
    technical_body = match.group(1) if match else technical
    # The core report is a valid HTML fragment without explicit body tags; remove
    # its document-level preamble before placing it into this integrated document.
    technical_body = re.sub(r"<!doctype[^>]*>|<meta[^>]*>|<title>.*?</title>|<style>.*?</style>", "", technical_body,
                            flags=re.I | re.S)
    technical_body = technical_body.replace("蛋白组学分析报告（新手解释版）", "技术附录：蛋白组学分析报告")
    integrated = readable + f"<section class='technical-annex'><h2>完整分析、图件与候选验证</h2>{technical_body}</section></main></body></html>"
    readable_out = ROOT / "report_readable_CN.html"
    readable_out.write_text(readable + "</main></body></html>", encoding="utf-8")
    current_report.write_text(integrated, encoding="utf-8")
    print(current_report)


if __name__ == "__main__":
    main()
