#!/usr/bin/env python3
"""Audit raw MS files and create a safe, reproducible DDA/DIA reprocessing handoff.

This utility deliberately does not execute DIA-NN, FragPipe, MaxQuant, or vendor
software. Search parameters are study-specific; silently guessing them would make
downstream differential proteomics unreliable. It creates the files needed to run
an explicitly reviewed search, then hands the resulting protein matrix to the
quantitative analysis workflow.
"""

import argparse
import csv
import hashlib
import json
from collections import Counter
from datetime import date
from pathlib import Path


RAW_SUFFIXES = {".raw", ".mzml", ".mzxml", ".mgf", ".wiff", ".d"}


def sha256(path):
    """Hash regular files; directory-format acquisitions are recorded by path only."""
    if path.is_dir():
        return "directory_format_not_hashed"
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def raw_files(root):
    return sorted(path for path in root.rglob("*") if (path.is_file() or path.suffix.lower() == ".d")
                  and path.suffix.lower() in RAW_SUFFIXES)


def read_sample_sheet(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or "raw_file" not in rows[0]:
        raise ValueError("Sample sheet must contain a raw_file column.")
    return rows


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", required=True, help="Directory containing .raw/.mzML/.wiff/.d/MS files")
    parser.add_argument("--out", required=True, help="Output directory for the preflight package")
    parser.add_argument("--acquisition", choices=["DDA", "DIA"], help="Required before a search can be executed")
    parser.add_argument("--sample-sheet", help="CSV with raw_file, sample_id, group and optional patient_id/batch")
    parser.add_argument("--organism", help="Organism, e.g. hsapiens; required before a search can be executed")
    parser.add_argument("--fasta", help="Reviewed FASTA path and release identifier; required before execution")
    parser.add_argument("--spectral-library", help="DIA spectral-library path; optional only for library-free DIA-NN")
    parser.add_argument("--enzyme", default="trypsin", help="Declared digestion enzyme; default: trypsin")
    parser.add_argument("--fixed-mod", action="append", default=["Carbamidomethyl (C)"], help="May be repeated")
    parser.add_argument("--variable-mod", action="append", default=["Oxidation (M)"], help="May be repeated")
    parser.add_argument("--precursor-fdr", type=float, default=0.01)
    parser.add_argument("--protein-fdr", type=float, default=0.01)
    args = parser.parse_args()

    raw_root = Path(args.raw_dir).resolve()
    if not raw_root.is_dir():
        raise ValueError(f"Raw-data directory not found: {raw_root}")
    files = raw_files(raw_root)
    if not files:
        raise ValueError("No supported raw MS files found. Supported: .raw, .mzML, .mzXML, .mgf, .wiff, .d")

    output = Path(args.out)
    output.mkdir(parents=True, exist_ok=True)
    inventory = []
    for file in files:
        inventory.append({
            "raw_file": str(file.relative_to(raw_root)),
            "format": file.suffix.lower() or ".d",
            "bytes": file.stat().st_size,
            "sha256": sha256(file),
        })
    write_csv(output / "raw_file_inventory.csv", inventory, ["raw_file", "format", "bytes", "sha256"])

    if args.sample_sheet:
        samples = read_sample_sheet(Path(args.sample_sheet))
        known = {row["raw_file"] for row in inventory}
        missing = [row["raw_file"] for row in samples if row["raw_file"] not in known]
        if missing:
            raise ValueError(f"Sample sheet references raw files absent from --raw-dir: {missing}")
        fields = sorted({key for row in samples for key in row})
        write_csv(output / "sample_sheet_checked.csv", samples, fields)
    else:
        samples = [{"raw_file": row["raw_file"], "sample_id": Path(row["raw_file"]).stem, "group": "UNCONFIRMED",
                    "patient_id": "", "batch": ""} for row in inventory]
        write_csv(output / "sample_sheet_template.csv", samples, ["raw_file", "sample_id", "group", "patient_id", "batch"])

    groups = [row.get("group", "") for row in samples if row.get("group") and row.get("group") != "UNCONFIRMED"]
    group_counts = dict(Counter(groups))
    blocking = []
    if not args.acquisition:
        blocking.append("未确认采集方式（DDA 或 DIA）")
    if not args.organism:
        blocking.append("未确认物种")
    if not args.fasta:
        blocking.append("未提供经审阅的 FASTA 数据库及其版本")
    if not args.sample_sheet:
        blocking.append("未确认样本分组、配对关系和批次")
    if args.acquisition == "DIA" and not args.spectral_library:
        blocking.append("DIA 未提供谱图库；需明确采用 library-free DIA-NN 或提供谱图库")
    if args.sample_sheet and (not groups or any(count < 3 for count in group_counts.values())):
        blocking.append("样本组别未完成或至少一个组少于 3 个样本；不能进入默认两组差异分析")

    software = "DIA-NN" if args.acquisition == "DIA" else "FragPipe/MSFragger" if args.acquisition == "DDA" else "UNCONFIRMED"
    parameters = {
        "analysis_date": str(date.today()), "raw_directory": str(raw_root), "acquisition": args.acquisition or "UNCONFIRMED",
        "suggested_software": software, "organism": args.organism or "UNCONFIRMED", "fasta": args.fasta or "UNCONFIRMED",
        "spectral_library": args.spectral_library or "UNCONFIRMED", "enzyme": args.enzyme,
        "fixed_modifications": args.fixed_mod, "variable_modifications": args.variable_mod,
        "precursor_fdr": args.precursor_fdr, "protein_fdr": args.protein_fdr,
        "raw_file_count": len(inventory), "group_counts": group_counts, "blocking_items": blocking,
        "ready_for_search_execution": not blocking,
    }
    (output / "reprocessing_manifest.json").write_text(json.dumps(parameters, indent=2, ensure_ascii=False), encoding="utf-8")

    template = output / ("diann_parameters.yaml" if args.acquisition == "DIA" else "fragpipe_parameters.md")
    if args.acquisition == "DIA":
        template.write_text(
            "# Review every value before running DIA-NN\n"
            f"fasta: {parameters['fasta']}\norganism: {parameters['organism']}\n"
            f"library: {parameters['spectral_library']}\nprecursor_fdr: {args.precursor_fdr}\nprotein_fdr: {args.protein_fdr}\n"
            f"enzyme: {args.enzyme}\nfixed_modifications: {', '.join(args.fixed_mod)}\nvariable_modifications: {', '.join(args.variable_mod)}\n"
            "# Add instrument-specific mass-accuracy, RT and quantification settings after review.\n", encoding="utf-8")
    else:
        template.write_text(
            "# FragPipe/MSFragger review template\n"
            f"FASTA: {parameters['fasta']}\nOrganism: {parameters['organism']}\nEnzyme: {args.enzyme}\n"
            f"Fixed modifications: {', '.join(args.fixed_mod)}\nVariable modifications: {', '.join(args.variable_mod)}\n"
            f"PSM/peptide/protein FDR target: {args.protein_fdr}\n"
            "Set instrument-specific precursor/fragment tolerances, digestion rules, quantification method and match-between-runs policy explicitly.\n", encoding="utf-8")

    next_step = (
        "# Run only after the manifest has no blocking_items and the reviewed search has exported a protein matrix.\n"
        "python proteomics/scripts/run_proteomics_matrix.py --input <protein_matrix.csv> "
        "--metadata <sample_metadata.csv> --case-label <case> --control-label <control> --out <analysis_output>\n"
    )
    (output / "next_step_command.sh").write_text(next_step, encoding="utf-8")
    plan = ["# 原始质谱数据重处理预检", "", f"- 原始文件：{len(inventory)} 个", f"- 建议软件：{software}",
            f"- 组别计数：{group_counts or '未确认'}", "", "## 执行边界", "本模块不运行质谱检索，也不会猜测仪器容差、酶切、修饰、谱图库或 FASTA 版本。",
            "审阅 `reprocessing_manifest.json` 与参数模板后，在已验证的软件环境中执行检索/定量。", "", "## 阻断项"]
    plan.extend([f"- {item}" for item in blocking] or ["- 无；仍应由研究者审阅参数模板后执行。"])
    plan.extend(["", "## 必须保留的审计材料", "- 原始文件清单与 SHA-256", "- 软件版本、命令、完整参数与日志", "- FASTA 文件及 release/version", "- PSM、肽段和蛋白 FDR 设置", "- 导出的蛋白定量矩阵和样本元数据"])
    (output / "reprocessing_plan.md").write_text("\n".join(plan) + "\n", encoding="utf-8")
    print(f"Created raw-data preflight package: {output}")


if __name__ == "__main__":
    main()
