"""Local R backend for design-aware testing and preranked enrichment."""
import subprocess
from pathlib import Path

import html
import pandas as pd


def run_r(script, tables, *args):
    subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_name(script)),
                    str(tables.resolve()), *map(str, args)], check=True)


def fit_model(args, tables, metadata, matrix, case, control, limits):
    order = case + control
    design = pd.DataFrame({"sample_id": order, "arm": [1]*len(case) + [0]*len(control)})
    meta = metadata.set_index("sample_id").loc[order]
    for kind, names in (("factor", args.factor), ("numeric", args.numeric)):
        for key in names:
            if key not in meta or meta[key].fillna("").str.strip().eq("").any():
                raise ValueError(f"Missing model variable: {key}")
            design[f"{kind}_{key}"] = meta[key].str.strip().values
    design.to_csv(tables / "design_input.csv", index=False)
    matrix = matrix[order]
    matrix.to_csv(tables / "expression_input.csv", index_label="id")
    diag = pd.DataFrame({"id": matrix.index, "mean_log2": matrix.mean(axis=1),
                         "case_missing": matrix[case].isna().mean(axis=1),
                         "control_missing": matrix[control].isna().mean(axis=1)})
    diag["gap"] = diag.case_missing - diag.control_missing
    diag.to_csv(tables / "missingness.csv", index=False)
    run_r("advanced.R", tables, "paired" if args.paired else "independent",
          args.fdr, args.log2fc, *limits)
    return pd.read_csv(tables / "primary_fit.csv").set_index("id")


def grade_results(result, tables):
    grades = pd.read_csv(tables / "stability.csv")
    merged = result.merge(grades, on="id", validate="one_to_one")
    merged.sort_values(["grade", "fdr_bh"]).to_csv(tables / "candidate_evidence.csv", index=False)
    return merged


def gsea(args, tables, result):
    ranks = result.loc[result.gene.ne(""), ["gene", "statistic", "mean_log2_abundance"]]
    ranks = ranks.sort_values(["mean_log2_abundance","gene"], ascending=[False,True], kind="stable")
    ranks = ranks.drop_duplicates("gene").sort_values(["statistic","gene"],ascending=[False,True])
    ranks[["gene","statistic"]].to_csv(tables / "gsea_ranking.csv", index=False)
    run_r("prerank.R", tables, Path(args.gmt).resolve())
    frame = pd.read_csv(tables / "gsea.csv")
    edges = frame[["pathway","leadingEdge"]].dropna().copy()
    edges["gene"] = edges.pop("leadingEdge").str.split(";")
    edges.explode("gene").merge(result[["gene","accession"]],on="gene").to_csv(
        tables / "leading_edge.csv", index=False)
    return frame


def appendix(args, tables, result, pathways):
    zh = args.report_language == "zh"
    output = "<h2>" + ("模型与稳健性" if zh else "Model and robustness") + "</h2>"
    if args.model == "limma":
        summary = pd.read_csv(tables / "sensitivity_summary.csv")
        diag = pd.read_csv(tables / "missingness.csv")
        gap = int((diag.gap.abs() >= .3).sum())
        count = int(result.grade.eq("A").sum())
        flips = int((~result.low_tail_same).sum())
        output += (f"<p>主模型不填补缺失值。另将缺失替换为各样本第 1 百分位数，仅作低丰度压力测试。{flips} 个受检蛋白的方向未保持。{gap} 个蛋白的组间缺失率相差至少 30 个百分点，不能据此判定缺失机制。"
                   f"按 50%、70%、90% 检出率重新拟合。A 级 {count} 个，主分析及三档均严格显著同向，低丰度压力测试及逐一样本或整对剔除后重拟合效应均同向。"
                   "B 为其他严格显著，C 仅过 FDR，D 未过 FDR。等级只反映本队列证据。</p>" if zh else
                   f"<p>No primary imputation. A requires direction stability with sample 1st percentile substitution too. {gap} proteins with missingness gap ≥30 pp. A ({count}) requires strict concordance across all thresholds and consistent leave-one-unit-out direction. B other strict, C FDR only, D remaining.</p>")
        output += summary.to_html(index=False)
        output += '<p><a href="tables/sensitivity_proteins.csv">sensitivity_proteins.csv</a> · <a href="tables/missingness.csv">missingness.csv</a></p>'
        output += '<a href="tables/candidate_evidence.csv">candidate_evidence.csv</a>'
        output += result.sort_values(["grade","fdr_bh"])[["gene","accession","grade","same","total","loo_min","loo_max"]].head(10).to_html(index=False)
    if pathways is not None:
        n = int((pathways.padj < args.fdr).sum())
        missing = int(pathways.padj.isna().sum())
        output += f"<h2>GSEA · fgseaMultilevel</h2><p>NES &gt; 0 → {html.escape(args.case_label)} · BH FDR &lt; {args.fdr} · {n}/{len(pathways)} · seed 301 · nPermSimple 100000 · NA {missing} · {html.escape(Path(args.gmt).name)}</p>"
        if zh:
            output += "<p>按 limma 调节 t 值从高到低排序。基因集置换与自适应多层抽样，基因集交集限制为 10 至 500 个。正 NES 偏向实验组，负 NES 偏向对照组。曲线峰谷对应集中出现的位置，核心贡献基因见 leading edge。富集不代表通路活性。</p>"
        output += '<a href="tables/gsea.csv">GSEA CSV</a> · <a href="tables/leading_edge.csv">Leading edge</a>'
        output += pathways[["pathway","description","NES","padj"]].head(10).to_html(index=False)
        sig = pathways.loc[pathways.padj < args.fdr, ["pathway","description","NES","padj","leadingEdge"]]
        output += '<details><summary>GSEA · FDR &lt; ' + str(args.fdr) + '</summary><div style="max-height:480px;overflow:auto;overflow-wrap:anywhere">' + sig.to_html(index=False) + '</div></details>'
        output += "".join(f'<img src="figures/gsea_{i+1}.png" width="560">' for i in range(min(3,len(pathways))))
    return output
