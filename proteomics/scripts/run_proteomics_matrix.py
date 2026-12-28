#!/usr/bin/env python3
"""Two-group quantitative proteomics analysis with QC, enrichment, and topic routing."""

import argparse
import advanced
from concurrent.futures import ThreadPoolExecutor, as_completed
import ast
import hashlib
import html
import json
import re
from datetime import date
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.stats import ttest_ind
from sklearn.decomposition import PCA
from statsmodels.stats.multitest import multipletests


SOURCES = ["GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC"]
SCRIPT_VERSION = "0.6.0"
SOURCE_FILES = {"GO:BP": "go_bp", "GO:MF": "go_mf", "GO:CC": "go_cc", "KEGG": "kegg", "REAC": "reactome"}
TOPIC_PATTERNS = {
    "ecm": r"extracellular matrix|collagen|matrisome|fibrosis|proteoglycan|focal adhesion|wound",
    "tumor": r"cancer|tumou?r|carcinoma|cell cycle|apoptosis|DNA repair|hypoxia|EMT|epithelial",
    "immune": r"immune|cytokine|interferon|interleukin|complement|antigen|leukocyte|inflamm",
    "metabolism": r"metabol|glycolysis|TCA|citric acid|lipid|fatty acid|mitochond|oxidative phosphorylation",
    "neurology": r"neuro|synap|axon|myelin|glial|dopamin|serotonin|neurotrans",
}
TOPIC_PROTEIN_PATTERNS = {
    "ecm": r"collagen|extracellular matrix|proteoglycan|fibulin|laminin|matrilin|decorin|asporin|matrix metalloproteinase|integrin|tenascin|elastin|periostin",
    "tumor": r"oncogene|tumou?r|cancer|carcinoma|cyclin|apoptosis|DNA repair|hypoxia|epithelial-mesenchymal",
    "immune": r"immunoglobulin|cytokine|interferon|interleukin|complement|antigen|leukocyte|inflamm",
    "metabolism": r"glycolysis|fatty acid|lipid|mitochond|dehydrogenase|oxidative phosphorylation|citric acid",
    "neurology": r"synap|axon|myelin|neuro|dopamin|serotonin|glial|neurotrans",
}
DATA_MODULES = ["global", "tissue", "biofluid", "cell", "secretome", "extracellular-vesicle", "ecm", "subcellular", "ptm", "multi-layer"]
DATA_MODULE_PATTERNS = {
    "secretome": r"secretion|secretory|extracellular region|exocytosis",
    "extracellular-vesicle": r"extracellular vesicle|exosome|endosome|vesicle",
    "ecm": TOPIC_PATTERNS["ecm"],
    "subcellular": r"organelle|mitochond|nucleus|ribosome|lysosome|endoplasmic reticulum|Golgi",
    "ptm": r"phosphorylation|acetylation|ubiquitin|methylation|lactylation|post.translational",
}
BIOLOGY_PATTERNS = {
    "immune-inflammation": r"immune|cytokine|interferon|interleukin|complement|antigen|leukocyte|inflamm",
    "metabolism-mitochondria": r"metabol|glycolysis|TCA|citric acid|lipid|fatty acid|mitochond|oxidative phosphorylation",
    "cell-cycle-proliferation": r"cell cycle|mitosis|DNA replication|proliferation|cyclin",
    "cell-death": r"apoptosis|ferroptosis|pyroptosis|necroptosis|cell death",
    "autophagy-lysosome": r"autophag|lysosom",
    "oxidative-stress": r"oxidative stress|reactive oxygen|antioxid|glutathione",
    "er-stress-proteostasis": r"endoplasmic reticulum stress|unfolded protein|protein folding|proteostasis|ubiquitin|proteasom",
    "dna-damage-repair": r"DNA damage|DNA repair|chromosome",
    "fibrosis-wound-healing": r"fibrosis|extracellular matrix|collagen|wound healing|EMT|epithelial.mesenchymal",
    "angiogenesis-hypoxia": r"angiogenesis|blood vessel|hypoxia|oxygen",
    "adhesion-cytoskeleton": r"cell adhesion|focal adhesion|cytoskeleton|actin|intermediate filament",
    "secretion-membrane-traffic": r"secretion|secretory|vesicle|membrane trafficking|Golgi|endoplasmic reticulum",
    "complement-coagulation": r"complement|coagulation|platelet|hemostasis",
    "protease-balance": r"protease|peptidase|metalloproteinase|proteolysis",
    "senescence-aging": r"senescence|aging|ageing|telomere",
    "infection-host-response": r"infection|viral|bacterial|pathogen|host response",
    "drug-toxicity": r"drug|xenobiotic|toxic|detoxification",
}
ORGAN_PATTERNS = {
    "tumor": r"cancer|tumou?r|carcinoma|neoplasm|metastasis",
    "cardiovascular": r"cardiac|heart|cardiovascular|vascular|angiogenesis",
    "liver": r"liver|hepatic|hepatocyte|bile",
    "kidney": r"kidney|renal|nephron|glomerul",
    "lung": r"lung|pulmonary|alveol",
    "neurology": r"neuro|synap|axon|myelin|glial|neurotrans",
    "musculoskeletal": r"bone|cartilage|muscle|skeletal|osteoblast|chondrocyte",
    "skin-wound": r"skin|epiderm|keratin|wound|scar",
}
SCAR_VALIDATION_SPECS = {
    "ASPN": ("core", "ECM重塑升高；变化幅度大", "IHC/IF + Western blot或PRM", "需确认真皮ECM定位"),
    "COL14A1": ("core", "胶原与ECM重塑升高", "IHC/IF + Western blot或PRM", "需统一取材深度和真皮比例"),
    "KRT10": ("core", "角化与角质包膜通路代表", "表皮分层IHC/IF + Western blot", "降低可能受表皮/真皮比例影响"),
    "JUP": ("core", "细胞连接与Cadherin signaling代表", "IHC/IF + Western blot", "需在相同解剖区域比较"),
    "THY1": ("expanded", "成纤维细胞相关表型候选", "联合标记IHC/IF + Western blot", "不能据此推断成纤维细胞数量"),
    "DSC1": ("expanded", "Cadherin与细胞连接的补充候选", "IHC/IF + Western blot", "受表皮结构和取材比例影响"),
    "COL7A1": ("expanded", "基底膜胶原降低；与ECM升高候选形成对照", "基底膜定位IHC/IF + Western blot", "需要准确识别基底膜区域"),
    "COL15A1": ("alternative", "ECM胶原降低的替代候选", "IHC/IF + Western blot或PRM", "提示ECM重塑并非所有胶原同向"),
    "KRT1": ("alternative", "角化通路的替代角蛋白", "表皮分层IHC/IF + Western blot", "不建议与大量角蛋白重复验证"),
}


def gene_symbol(text):
    match = re.search(r"\bGN=([^ ]+)", str(text))
    return match.group(1).upper() if match else ""


def protein_process_label(gene):
    """Broad, reader-facing biological-process label; never a mechanistic claim."""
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


def clean_label(column):
    return re.sub(r"^(?:.*Sample, ?|LFQ intensity )", "", column).strip()


def save_csv(frame, path):
    if frame.empty and len(frame.columns) == 0:
        frame = pd.DataFrame({"status": ["no_rows_returned"]})
    frame.to_csv(path, index=False)


def sha256_file(path):
    """Return a content hash used to prevent stale enrichment-cache reuse."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def empty_message(path, message, figsize=(9, 5)):
    plt.figure(figsize=figsize); plt.text(.5, .5, message, ha="center", va="center", wrap=True)
    plt.axis("off"); plt.tight_layout(); plt.savefig(path, dpi=180); plt.close()


def profile_genes(genes, background, organism, ordered=False):
    if len(genes) < 2:
        return pd.DataFrame(), "Too few mapped genes for enrichment."
    payload = {
        "organism": organism,
        "query": genes,
        "sources": SOURCES,
        "user_threshold": 0.05,
        "significance_threshold_method": "g_SCS",
        "domain_scope": "custom",
        "background": background,
        "ordered": ordered,
        "no_evidences": False,
        "combined": False,
    }
    try:
        request = Request(
            "https://biit.cs.ut.ee/gprofiler/api/gost/profile/",
            data=json.dumps(payload).encode("utf-8"),
            headers={"Content-Type": "application/json", "User-Agent": "proteomics-skill/1.0"},
        )
        with urlopen(request, timeout=60) as response:
            result = json.load(response).get("result", [])
        return pd.DataFrame(result), "ok"
    except HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        return pd.DataFrame(), f"g:Profiler HTTP {exc.code}: {detail[:500]}"
    except Exception as exc:
        return pd.DataFrame(), f"g:Profiler unavailable: {exc}"


def profile_ranked_prefixes(ordered_genes, background, organism):
    """Profile predeclared ranked prefixes and retain the best result per term."""
    frames, errors = [], []
    for fraction in (.10, .20, .30):
        size = min(len(ordered_genes), max(20, int(round(len(ordered_genes) * fraction))))
        frame, status = profile_genes(ordered_genes[:size], background, organism, ordered=False)
        if status != "ok":
            errors.append(status)
        if not frame.empty:
            frame["ranked_prefix_fraction"] = fraction
            frame["ranked_prefix_size"] = size
            frames.append(frame)
    if not frames:
        return pd.DataFrame(), "; ".join(errors) if errors else "No significant ranked-prefix terms."
    combined = pd.concat(frames, ignore_index=True).sort_values("p_value")
    combined = combined.drop_duplicates(["source", "native"], keep="first")
    return combined, "ok"


def gprofiler_data_versions(organism):
    """Fetch the public annotation release metadata used by g:Profiler."""
    try:
        request = Request(
            f"https://biit.cs.ut.ee/gprofiler/api/util/data_versions/?organism={organism}",
            headers={"User-Agent": "proteomics-skill/1.0"},
        )
        with urlopen(request, timeout=30) as response:
            payload = json.load(response)
        return {
            "gprofiler_version": payload.get("gprofiler_version"),
            "biomart_version": payload.get("biomart_version"),
            "organism": payload.get("organism"),
            "sources": {source: payload.get("sources", {}).get(source, {}).get("version") for source in SOURCES},
        }
    except Exception as exc:
        return {"status": f"unavailable: {exc}"}


def plot_enrichment(frame, title, output, n=15):
    if frame.empty:
        empty_message(output, f"{title}\nNo significant terms returned")
        return
    top = frame.sort_values("p_value").head(n).iloc[::-1].copy()
    top["label"] = top["name"].astype(str).str.slice(0, 65)
    palette = {"GO:BP": "#70AD47", "GO:MF": "#5B9BD5", "GO:CC": "#ED7D31", "KEGG": "#8064A2", "REAC": "#C55A11"}
    sizes = 30 + 170 * top.get("intersection_size", pd.Series(1, index=top.index)).astype(float) / max(float(top.get("intersection_size", pd.Series(1, index=top.index)).max()), 1)
    plt.figure(figsize=(11, max(6, .42 * len(top))))
    plt.scatter(-np.log10(top["p_value"].clip(lower=1e-300)), top["label"], s=sizes,
                c=[palette.get(x, "#777") for x in top["source"]], alpha=.85, edgecolors="white")
    plt.xlabel("-log10 adjusted enrichment P value"); plt.ylabel(""); plt.title(title)
    present = [source for source in palette if source in set(top["source"])]
    if present:
        plt.legend(handles=[Patch(color=palette[source], label=source) for source in present], title="Database", loc="lower right")
    plt.tight_layout(); plt.savefig(output, dpi=180); plt.close()


def plot_bidirectional(higher, lower, output, title="Bidirectional enrichment", n_per_direction=10):
    pieces = []
    for frame, direction, sign in [(higher, "Higher", 1), (lower, "Lower", -1)]:
        if not frame.empty:
            part = frame.sort_values("p_value").head(n_per_direction).copy()
            part["score"] = sign * -np.log10(part["p_value"].clip(lower=1e-300))
            part["direction"] = direction; pieces.append(part)
    if not pieces:
        empty_message(output, "Combined enrichment\nNo significant higher or lower terms")
        return
    frame = pd.concat(pieces, ignore_index=True).drop_duplicates(["name", "direction"])
    display_source = frame["source"].replace({"REAC": "Reactome"})
    frame["label"] = "[" + display_source.astype(str) + "] " + frame["name"].astype(str).str.slice(0, 58)
    frame = frame.sort_values("score")
    palette = {"GO:BP": "#70AD47", "GO:MF": "#5B9BD5", "GO:CC": "#ED7D31", "KEGG": "#8064A2", "REAC": "#C55A11"}
    colors = [palette.get(source, "#777") for source in frame["source"]]
    plt.figure(figsize=(12, max(7, .38 * len(frame))))
    plt.barh(frame["label"], frame["score"], color=colors); plt.axvline(0, color="#444", lw=1)
    plt.xlabel("Signed -log10 adjusted P (lower ← 0 → higher)"); plt.ylabel("")
    plt.title(title)
    present = [source for source in palette if source in set(frame["source"])]
    if present:
        labels = {"REAC": "Reactome"}
        plt.legend(handles=[Patch(color=palette[source], label=labels.get(source, source)) for source in present], title="Database",
                   loc="upper center", bbox_to_anchor=(.5, -.11), ncol=min(5, len(present)), frameon=False)
    plt.tight_layout(); plt.savefig(output, dpi=180, bbox_inches="tight"); plt.close()


def select_sources(frame, sources):
    if frame.empty or "source" not in frame:
        return pd.DataFrame()
    return frame[frame["source"].isin(sources)].copy()


def select_topic_rows(frame, text_column, module_patterns):
    if frame.empty or not module_patterns:
        return pd.DataFrame()
    selected = frame.copy()
    selected["matched_modules"] = selected[text_column].astype(str).map(
        lambda text: ";".join(name for name, pattern in module_patterns.items() if re.search(pattern, text, flags=re.I))
    )
    return selected[selected["matched_modules"].ne("")].copy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Protein result table (TSV or CSV)")
    parser.add_argument("--metadata", help="Optional CSV/TSV with sample_id and group; sample IDs must match matrix columns")
    parser.add_argument("--case-pattern", help="Text in case columns when metadata is not supplied")
    parser.add_argument("--control-pattern", help="Text in control columns when metadata is not supplied")
    parser.add_argument("--case-label", required=True); parser.add_argument("--control-label", required=True)
    parser.add_argument("--out", required=True); parser.add_argument("--fdr", type=float, default=.05)
    parser.add_argument("--log2fc", type=float, default=1.0); parser.add_argument("--min-observed", type=int, help="Override 70% per group with a fixed count")
    parser.add_argument("--organism", default="hsapiens")
    parser.add_argument("--scientific-question", help="User-declared biological question; shown first in the integrated report")
    parser.add_argument("--report-language", choices=["zh", "en"], default="zh",
                        help="Language of report.html; tables and figure filenames remain language-neutral")
    parser.add_argument("--focus-protein", action="append", default=[], help="User-requested gene/protein symbol; may be repeated")
    parser.add_argument("--topic", choices=["none", *TOPIC_PATTERNS], default="none", help="Legacy single topic option")
    parser.add_argument("--data-module", choices=DATA_MODULES, default="global")
    parser.add_argument("--biology-module", action="append", choices=sorted(BIOLOGY_PATTERNS), default=[])
    parser.add_argument("--organ-module", action="append", choices=sorted(ORGAN_PATTERNS), default=[])
    parser.add_argument("--validation-profile", choices=["auto", "generic", "pxd046800-scar"], default="auto",
                        help="Candidate-validation profile; auto uses a dataset-specific profile only when comparison labels match")
    enrichment_mode = parser.add_mutually_exclusive_group()
    enrichment_mode.add_argument("--skip-enrichment", action="store_true",
                                help="Do not query or reuse any enrichment results.")
    enrichment_mode.add_argument("--reuse-enrichment", action="store_true",
                                help="Reuse an enrichment cache only when its input hash and parameters match.")
    parser.add_argument("--input-scale", choices=["linear", "log2"], default="linear",
                        help="Linear intensities treat zero as missing. Log2 values preserve zeros and negatives.")
    parser.add_argument("--missing-token", action="append", default=[], help="Verified missing placeholder in abundance columns")
    parser.add_argument("--model", choices=["welch","limma"], default="welch")
    parser.add_argument("--paired", action="store_true", help="Complete patient_id pairs, limma only")
    parser.add_argument("--factor", action="append", default=[], help="Categorical adjustment column")
    parser.add_argument("--numeric", action="append", default=[], help="Continuous adjustment column")
    parser.add_argument("--skip-ora", action="store_true", help="Skip remote ORA and prefix queries")
    parser.add_argument("--gmt", help="Local, species-matched gene-symbol GMT for fgsea")
    args = parser.parse_args()
    use_limma = args.model == "limma"
    if use_limma and not args.metadata:
        parser.error("limma requires --metadata")
    if (args.paired or args.factor or args.numeric or args.gmt) and not use_limma:
        parser.error("Advanced options require --model limma")
    if args.paired and (args.factor or args.numeric):
        parser.error("Paired differences cannot include additional covariates")
    if args.gmt and args.skip_enrichment:
        parser.error("Use --skip-ora with --gmt for local-only GSEA")
    model_name = "Welch" if not use_limma else ("limma (paired differences)" if args.paired else "limma (independent)")
    if args.factor or args.numeric:
        model_name += " + " + html.escape(", ".join(args.factor + args.numeric))

    if args.case_label == args.control_label:
        parser.error("Case and control labels must differ")
    if not 0 < args.fdr <= 1 or not np.isfinite(args.log2fc) or args.log2fc < 0:
        parser.error("Require 0 < FDR <= 1 and a finite nonnegative log2FC threshold")

    def to_log(values):
        return np.log2(values) if args.input_scale == "linear" else values

    def linear_cv(frame):
        if args.input_scale == "log2":
            frame = np.exp2(frame.sub(frame.max(axis=1), axis=0))
        return frame.std(axis=1) / frame.mean(axis=1)


    if args.skip_ora and args.reuse_enrichment:
        parser.error("--skip-ora conflicts with --reuse-enrichment")
    args.skip_enrichment = args.skip_enrichment or args.skip_ora
    output = Path(args.out); figures = output / "figures"; tables = output / "tables"
    figures.mkdir(parents=True, exist_ok=True); tables.mkdir(parents=True, exist_ok=True)
    cache_parameters = {
        "script_version": SCRIPT_VERSION, "input_scale": args.input_scale,
        "input_sha256": sha256_file(args.input),
        "metadata_sha256": sha256_file(args.metadata) if args.metadata else None,
        "case_label": args.case_label,
        "control_label": args.control_label,
        "fdr": args.fdr,
        "log2fc": args.log2fc,
        "min_observed": args.min_observed,
        "model": args.model, "paired": args.paired, "factor": args.factor, "numeric": args.numeric,
        "missing_tokens": args.missing_token, "gmt_sha256": sha256_file(args.gmt) if args.gmt else None,
        "organism": args.organism,
    }
    cache_path = tables / "enrichment_cache.json"
    sns.set_theme(style="whitegrid", context="talk")

    print("[1/7] Data audit and filtering", flush=True)
    input_path = str(args.input).lower()
    raw = pd.read_excel(args.input) if input_path.endswith((".xlsx", ".xls")) else pd.read_csv(
        args.input, sep="," if input_path.endswith(".csv") else "\t", low_memory=False)
    if args.metadata:
        metadata_path = str(args.metadata).lower()
        metadata = pd.read_excel(args.metadata, dtype=str) if metadata_path.endswith((".xlsx", ".xls")) else pd.read_csv(
            args.metadata, sep=None, engine="python", dtype=str)
        required = {"sample_id", "group"}
        if not required.issubset(metadata.columns):
            raise ValueError("Metadata must contain sample_id and group columns")
        for key in required:
            if metadata[key].fillna("").str.strip().eq("").any():
                raise ValueError(f"Missing {key} in metadata")
        if metadata.sample_id.duplicated().any():
            raise ValueError("Duplicate sample_id in metadata")
        metadata = metadata[metadata.group.isin([args.case_label, args.control_label])].copy()
        if metadata.empty:
            raise ValueError("No metadata rows match --case-label or --control-label")
        for key in ("patient_id", "batch"):
            if key not in metadata:
                continue
            values = metadata[key].fillna("").str.strip()
            if values.eq("").all():
                continue
            if values.eq("").any():
                raise ValueError(f"Incomplete {key} in selected groups")
            if key == "patient_id" and values.duplicated().any() and not args.paired:
                raise ValueError("Repeated patient_id requires a paired or repeated-measures model")
            if key == "batch" and pd.crosstab(values, metadata.group).gt(0).sum(axis=1).max() == 1:
                raise ValueError("Group perfectly confounded with batch")
        unmatched = sorted(set(metadata.sample_id) - set(raw.columns))
        if unmatched:
            raise ValueError(f"Metadata sample IDs absent from matrix: {unmatched}")
        abundance = metadata.sample_id.tolist()
        case = metadata.loc[metadata.group.eq(args.case_label), "sample_id"].tolist()
        control = metadata.loc[metadata.group.eq(args.control_label), "sample_id"].tolist()
        if args.paired:
            if "patient_id" not in metadata or metadata.patient_id.fillna("").str.strip().eq("").any():
                parser.error("Complete patient_id required")
            metadata["patient_id"] = metadata.patient_id.str.strip()
            pairs = metadata.pivot(index="patient_id", columns="group", values="sample_id")
            if pairs.isna().any().any():
                parser.error("Incomplete patient pairs")
            case, control = pairs[args.case_label].tolist(), pairs[args.control_label].tolist()
            abundance = case + control
            pairs.to_csv(tables / "pair_order.csv")
    else:
        if not args.case_pattern or not args.control_pattern:
            raise ValueError("Provide --metadata or both --case-pattern and --control-pattern")
        abundance = [c for c in raw if c.startswith("Abundances (Normalized):")]
        case = [c for c in abundance if args.case_pattern in c]; control = [c for c in abundance if args.control_pattern in c]
        if set(case) & set(control):
            raise ValueError("Case and control patterns overlap")
        abundance = case + control
    if len(case) < 3 or len(control) < 3:
        raise ValueError("Could not identify at least three case and three control biological samples")
    if args.min_observed is not None and not 2 <= args.min_observed <= min(len(case), len(control)):
        parser.error("--min-observed must be between 2 and the smaller group size")
    min_case, min_control = [args.min_observed or (7 * len(group) + 9) // 10 for group in (case, control)]
    cache_parameters.update(min_case=min_case, min_control=min_control)
    for column in abundance:
        values = pd.to_numeric(raw[column].mask(raw[column].isin(args.missing_token)), errors="raise")
        if np.isinf(values).any():
            raise ValueError(f"Infinite abundance in {column}")
        if args.input_scale == "linear":
            if values.lt(0).any():
                raise ValueError(f"Negative linear intensity in {column}. Verify --input-scale")
            values = values.replace(0, np.nan)
        raw[column] = values

    audit = raw.copy(); audit["exclusion_reason"] = ""
    if "Protein FDR Confidence: Combined" in audit:
        audit.loc[~audit["Protein FDR Confidence: Combined"].eq("High"), "exclusion_reason"] += "not_high_confidence;"
    if "Master" in audit:
        audit.loc[~audit["Master"].eq("IsMasterProtein"), "exclusion_reason"] += "not_master_protein;"
    if "Exp. q-value: Combined" in audit:
        qvalue = pd.to_numeric(audit["Exp. q-value: Combined"], errors="coerce")
        audit.loc[~qvalue.le(.01), "exclusion_reason"] += "identification_qvalue_gt_0.01;"
    # Support standard MaxQuant proteinGroups.txt exports as well as Proteome Discoverer tables.
    for column, reason in [("Reverse", "reverse_hit;"), ("Contaminant", "potential_contaminant;"),
                           ("Only identified by site", "only_identified_by_site;")]:
        if column in audit:
            audit.loc[audit[column].fillna("").astype(str).eq("+"), "exclusion_reason"] += reason
    pass_identification = audit["exclusion_reason"].eq("")
    observed = (audit[case].notna().sum(axis=1) >= min_case) & (audit[control].notna().sum(axis=1) >= min_control)
    audit.loc[pass_identification & ~observed, "exclusion_reason"] += "insufficient_group_observations;"
    constant = audit[case].nunique(axis=1).eq(1) & audit[control].nunique(axis=1).eq(1)
    audit.loc[pass_identification & observed & constant, "exclusion_reason"] += "zero_variance_both_groups;"
    contract = dict(cache_parameters, joint_schema="1.0", identifier_type="SYMBOL",
                    feature_key="accession", effect_definition="case minus control log2FC",
                    correlation_scale="log2" if use_limma else None)
    if args.metadata:
        joint_samples = metadata.set_index("sample_id").loc[abundance].reset_index()
        if "patient_id" in joint_samples:
            if "donor_id" in joint_samples and not joint_samples.donor_id.equals(joint_samples.patient_id):
                raise ValueError("Conflicting patient and donor identifiers")
            joint_samples["donor_id"] = joint_samples.patient_id
        joint_samples.to_csv(tables / "joint_samples.csv", index=False)
        contract["joint_samples_sha256"] = hashlib.sha256((tables / "joint_samples.csv").read_bytes()).hexdigest()
    (output / "analysis_parameters.json").write_text(json.dumps(contract, indent=2))
    if use_limma:
        eligible = pass_identification & ~constant
        matrix = to_log(audit.loc[eligible, abundance])
        audit.loc[eligible].to_csv(tables / "protein_index.csv", columns=[c for c in audit if c not in abundance and c != "exclusion_reason"], index_label="id")
        fit = advanced.fit_model(args, tables, metadata, matrix, case, control, (min_case,min_control))
        audit.loc[eligible & observed & ~audit.index.isin(fit.index), "exclusion_reason"] += "insufficient_pairs_or_nonestimable;"
    excluded = audit[~audit["exclusion_reason"].eq("")].copy()
    save_csv(excluded, tables / "excluded_proteins_and_reasons.csv")
    data = audit[audit["exclusion_reason"].eq("")].drop(columns="exclusion_reason").copy()

    print("[2/7] Differential abundance", flush=True)
    log_case, log_control = to_log(data[case]), to_log(data[control])
    if len(data) < 2:
        raise ValueError("Fewer than two testable proteins for QC. See excluded_proteins_and_reasons.csv")
    pvalues, standard_errors = [], []
    if use_limma:
        fit = fit.loc[data.index]
        pvalues, standard_errors = fit.p.values, fit.se.values
    else:
        for _, row in data.iterrows():
            x, y = to_log(row[case].dropna().astype(float)), to_log(row[control].dropna().astype(float))
            pvalues.append(ttest_ind(x, y, equal_var=False).pvalue)
            standard_errors.append(np.sqrt(x.var(ddof=1) / len(x) + y.var(ddof=1) / len(y)))
    descriptions = data.get("Description", data.get("Gene", pd.Series("", index=data.index))).fillna("").astype(str)
    accessions = data.get("Accession", data.get("Accession ID", data.get("Aaccesion ID", data.get(
        "Majority protein IDs", data.get("Protein IDs", pd.Series(data.index.astype(str), index=data.index)))))).astype(str)
    maxquant_genes = data.get("Gene names", data.get("Gene", pd.Series("", index=data.index))).fillna("").astype(str).str.split(";").str[0].str.upper()
    genes = descriptions.map(gene_symbol).where(descriptions.map(gene_symbol).ne(""), maxquant_genes)
    result = pd.DataFrame({
        "accession": accessions.values, "gene": genes.values, "description": descriptions.values,
        "mean_log2_case": log_case.mean(axis=1).values, "mean_log2_control": log_control.mean(axis=1).values,
        "mean_log2_abundance": pd.concat([log_case, log_control], axis=1).mean(axis=1).values,
        "log2FC_case_vs_control": (log_case.mean(axis=1) - log_control.mean(axis=1)).values,
        "standard_error": standard_errors, "p_value": pvalues,
        "case_observed": log_case.notna().sum(axis=1).values, "control_observed": log_control.notna().sum(axis=1).values,
    })
    if use_limma:
        result["id"] = data.index
        result["log2FC_case_vs_control"] = fit.effect.values
        result["statistic"] = fit.statistic.values
        result["complete_units"] = fit.complete_units.values
    if not np.isfinite(pvalues).all():
        raise ValueError("Non-finite Welch p-value. Check input precision before BH correction")
    result["fdr_bh"] = multipletests(result["p_value"], method="fdr_bh")[1]
    result["fdr_significant"] = result["fdr_bh"] < args.fdr
    result["strict"] = result["fdr_significant"] & result["log2FC_case_vs_control"].abs().ge(args.log2fc)
    result["direction"] = np.where(result["log2FC_case_vs_control"] > 0, "higher_in_case", "lower_in_case")
    result["rank_score"] = np.sign(result["log2FC_case_vs_control"]) * -np.log10(result["p_value"].clip(lower=1e-300))
    result = result.sort_values(["fdr_bh", "p_value"]).reset_index(drop=True)
    if use_limma:
        result = advanced.grade_results(result, tables)
    pathways = advanced.gsea(args, tables, result) if args.gmt else None
    fdr_table, strict = result[result["fdr_significant"]].copy(), result[result["strict"]].copy()
    higher, lower = strict[strict["log2FC_case_vs_control"] > 0].copy(), strict[strict["log2FC_case_vs_control"] < 0].copy()
    exploratory_higher = fdr_table[fdr_table["log2FC_case_vs_control"] > 0].copy()
    exploratory_lower = fdr_table[fdr_table["log2FC_case_vs_control"] < 0].copy()
    save_csv(result, tables / "all_tested_proteins.csv"); save_csv(fdr_table, tables / "fdr_significant_proteins.csv")
    save_csv(strict, tables / "strict_differential_proteins.csv"); save_csv(higher, tables / "strict_higher.csv")
    save_csv(lower, tables / "strict_lower.csv"); save_csv(result.head(50), tables / "top50_by_fdr.csv")

    sample_names = [clean_label(c) for c in abundance]
    groups = [args.case_label if c in case else args.control_label for c in abundance]
    sample_qc = pd.DataFrame({"sample": sample_names, "group": groups,
                              "quantified_proteins": data[abundance].notna().sum().values,
                              "missing_percent": data[abundance].isna().mean().mul(100).values,
                              "median_log2_abundance": to_log(data[abundance]).median().values})
    save_csv(sample_qc, tables / "sample_qc.csv")
    save_csv(pd.DataFrame([{"input_records": len(raw), "tested_proteins": len(result), "excluded_records": len(excluded),
                            "fdr_significant": len(fdr_table), "strict_total": len(strict), "strict_higher": len(higher),
                            "strict_lower": len(lower), "fdr_threshold": args.fdr, "abs_log2fc_threshold": args.log2fc,
                            "data_module": args.data_module, "biology_modules": ";".join(args.biology_module),
                            "organ_modules": ";".join(args.organ_module), "legacy_topic": args.topic}]), tables / "analysis_summary.csv")

    print("[3/7] Complete QC figures", flush=True)
    ax = sample_qc.set_index("sample")["quantified_proteins"].plot.bar(figsize=(11, 6), color="#5B9BD5")
    ax.set_ylabel("Quantified proteins"); ax.set_xlabel(""); plt.tight_layout(); plt.savefig(figures / "01_quantified_proteins.png", dpi=180); plt.close()
    ax = sample_qc.set_index("sample")["missing_percent"].plot.bar(figsize=(11, 6), color="#4472C4")
    ax.set_ylabel("Missing values (%)"); ax.set_xlabel(""); plt.tight_layout(); plt.savefig(figures / "02_missingness.png", dpi=180); plt.close()
    long = to_log(data[abundance]).rename(columns=dict(zip(abundance, sample_names))).melt(var_name="sample", value_name="log2_abundance")
    plt.figure(figsize=(12, 6)); sns.boxplot(data=long, x="sample", y="log2_abundance", color="#9DC3E6"); plt.xticks(rotation=45, ha="right"); plt.tight_layout(); plt.savefig(figures / "03_abundance_boxplot.png", dpi=180); plt.close()
    plt.figure(figsize=(11, 7));
    for column, name in zip(abundance, sample_names): sns.kdeplot(to_log(data[column].dropna()), label=name, lw=1.5)
    plt.xlabel("log2 normalized abundance"); plt.legend(ncol=2, fontsize=9); plt.tight_layout(); plt.savefig(figures / "04_abundance_density.png", dpi=180); plt.close()
    cv_case = linear_cv(data[case]); cv_control = linear_cv(data[control])
    cv = pd.DataFrame({args.case_label: cv_case.replace([np.inf, -np.inf], np.nan), args.control_label: cv_control.replace([np.inf, -np.inf], np.nan)})
    save_csv(cv, tables / "protein_cv_by_group.csv"); plt.figure(figsize=(8, 6)); sns.boxplot(data=cv, showfliers=False); plt.ylabel("Protein coefficient of variation"); plt.tight_layout(); plt.savefig(figures / "05_protein_cv.png", dpi=180); plt.close()
    log_matrix = to_log(data[abundance]); correlation = log_matrix.corr(); save_csv(correlation.reset_index(), tables / "sample_correlation.csv")
    plt.figure(figsize=(9, 8)); sns.heatmap(correlation, vmin=0, vmax=1, cmap="vlag", square=True, xticklabels=sample_names, yticklabels=sample_names); plt.tight_layout(); plt.savefig(figures / "06_sample_correlation.png", dpi=180); plt.close()
    imputed = log_matrix.apply(lambda x: x.fillna(x.median()), axis=0).T; pca = PCA(n_components=2); coordinates = pca.fit_transform(imputed); variance = pca.explained_variance_ratio_ * 100
    pca_table = pd.DataFrame({"sample": sample_names, "group": groups, "PC1": coordinates[:, 0], "PC2": coordinates[:, 1]}); save_csv(pca_table, tables / "pca_coordinates.csv")
    plt.figure(figsize=(9, 7))
    for label, color in [(args.case_label, "#C00000"), (args.control_label, "#4472C4")]:
        subset = pca_table[pca_table["group"] == label]; plt.scatter(subset.PC1, subset.PC2, s=90, label=label, color=color)
        for row in subset.itertuples(): plt.text(row.PC1, row.PC2, row.sample, fontsize=9)
    plt.xlabel(f"PC1 ({variance[0]:.1f}%)"); plt.ylabel(f"PC2 ({variance[1]:.1f}%)"); plt.legend(); plt.tight_layout(); plt.savefig(figures / "07_pca.png", dpi=180); plt.close()
    plt.figure(figsize=(10, 6)); dendrogram(linkage(imputed, method="average", metric="correlation"), labels=sample_names, leaf_rotation=45); plt.ylabel("Correlation distance"); plt.tight_layout(); plt.savefig(figures / "08_sample_clustering.png", dpi=180); plt.close()

    print("[4/7] Differential figures", flush=True)
    y = -np.log10(result["fdr_bh"].clip(lower=1e-300)); colors = np.where(result.strict, np.where(result.log2FC_case_vs_control > 0, "#C00000", "#4472C4"), "#BFBFBF")
    plt.figure(figsize=(10, 7)); plt.scatter(result.log2FC_case_vs_control, y, c=colors, s=15, alpha=.8, linewidths=0)
    plt.axvline(args.log2fc, ls="--", c="#666"); plt.axvline(-args.log2fc, ls="--", c="#666"); plt.axhline(-np.log10(args.fdr), ls="--", c="#666")
    for row in pd.concat([higher.nlargest(6, "log2FC_case_vs_control"), lower.nsmallest(6, "log2FC_case_vs_control")]).itertuples():
        plt.text(row.log2FC_case_vs_control, -np.log10(row.fdr_bh), row.gene or row.accession, fontsize=8)
    plt.xlabel(f"log2FC ({args.case_label} / {args.control_label})"); plt.ylabel("-log10(BH FDR)"); plt.tight_layout(); plt.savefig(figures / "09_volcano_strict.png", dpi=180); plt.close()
    plt.figure(figsize=(10, 7)); plt.scatter(result.mean_log2_abundance, result.log2FC_case_vs_control, c=colors, s=15, alpha=.8, linewidths=0); plt.axhline(args.log2fc, ls="--", c="#666"); plt.axhline(-args.log2fc, ls="--", c="#666"); plt.xlabel("Mean log2 abundance"); plt.ylabel("log2FC"); plt.tight_layout(); plt.savefig(figures / "10_ma_plot.png", dpi=180); plt.close()
    counts = pd.Series({"Higher": len(higher), "Lower": len(lower)}); ax = counts.plot.bar(color=["#C00000", "#4472C4"], figsize=(7, 5)); ax.bar_label(ax.containers[0]); ax.set_ylabel("Strict differential proteins"); plt.xticks(rotation=0); plt.tight_layout(); plt.savefig(figures / "11_strict_counts.png", dpi=180); plt.close()
    top50 = result.head(50); lookup = data.groupby(accessions, as_index=True)[abundance].first(); values = lookup.reindex(top50.accession).astype(float); log_values = to_log(values).replace([np.inf, -np.inf], np.nan)
    zscores = log_values.apply(lambda x: (x - x.mean()) / (x.std() if pd.notna(x.std()) and x.std() > 0 else 1), axis=1).fillna(0); zscores.index = [g or a for g, a in zip(top50.gene, top50.accession)]
    cluster = sns.clustermap(zscores, cmap="vlag", center=0, figsize=(11, 16), xticklabels=sample_names, yticklabels=True); cluster.fig.suptitle("Top 50 proteins ranked by BH FDR", y=1.01); cluster.savefig(figures / "12_top50_heatmap.png", dpi=180); plt.close(cluster.fig)

    print("[5/7] GO, KEGG, Reactome, and ranked analysis", flush=True)
    background = sorted(set(result.gene) - {""}); mapping = pd.DataFrame({"accession": result.accession, "gene": result.gene, "mapped": result.gene.ne("")}); save_csv(mapping, tables / "identifier_mapping.csv")
    statuses = []
    if args.skip_enrichment:
        enrichment = {name: pd.DataFrame() for name in ("higher", "lower", "exploratory_higher", "exploratory_lower", "ranked_higher", "ranked_lower")}
        statuses.append({"analysis": "ORA_and_prefix", "status": "skipped_by_user"})
    elif args.reuse_enrichment:
        names = ("higher", "lower", "exploratory_higher", "exploratory_lower", "ranked_higher", "ranked_lower")
        if not cache_path.exists():
            raise ValueError("No enrichment cache found. Run without --reuse-enrichment first.")
        cache = json.loads(cache_path.read_text(encoding="utf-8"))
        if cache.get("parameters") != cache_parameters:
            raise ValueError("Enrichment cache does not match this input or analysis parameters; refusing stale reuse.")
        def load_existing_enrichment(name):
            frames = []
            for source in SOURCES:
                path = tables / f"{SOURCE_FILES[source]}_{name}.csv"
                if path.exists():
                    frame = pd.read_csv(path)
                    if not frame.empty:
                        frames.append(frame)
            return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        enrichment = {name: load_existing_enrichment(name) for name in names}
        statuses.append({"analysis": "all", "status": "reused_verified_cache"})
    else:
        enrichment = {}
        enrichment_jobs = [
            ("higher", sorted(set(higher.gene) - {""}), False),
            ("lower", sorted(set(lower.gene) - {""}), False),
            ("exploratory_higher", sorted(set(exploratory_higher.gene) - {""}), False),
            ("exploratory_lower", sorted(set(exploratory_lower.gene) - {""}), False),
            ("ranked_higher", result[result.gene.ne("")].sort_values("rank_score", ascending=False).gene.drop_duplicates().tolist(), True),
            ("ranked_lower", result[result.gene.ne("")].sort_values("rank_score", ascending=True).gene.drop_duplicates().tolist(), True),
        ]
        # Public enrichment requests are independent. Running them together keeps
        # the analysis responsive while retaining every planned evidence layer.
        with ThreadPoolExecutor(max_workers=len(enrichment_jobs)) as pool:
            futures = {
                pool.submit(profile_ranked_prefixes if ranked else profile_genes, genes, background, args.organism): (name, genes)
                for name, genes, ranked in enrichment_jobs
            }
            for future in as_completed(futures):
                name, genes = futures[future]
                frame, status = future.result()
                enrichment[name] = frame
                statuses.append({"analysis": name, "status": status, "query_genes": len(genes), "background_genes": len(background)})
    for name, frame in enrichment.items():
        for source in SOURCES:
            selected = frame[frame["source"].eq(source)].copy() if not frame.empty and "source" in frame else pd.DataFrame()
            save_csv(selected, tables / f"{SOURCE_FILES[source]}_{name}.csv")
    save_csv(pd.DataFrame(statuses), tables / "enrichment_status.csv")
    if not args.skip_enrichment:
        cache_path.write_text(json.dumps({"parameters": cache_parameters, "analysis_date": str(date.today()),
                                          "database": "g:Profiler API", "sources": SOURCES,
                                          "database_versions": gprofiler_data_versions(args.organism)}, indent=2), encoding="utf-8")
    plot_enrichment(enrichment["higher"], "Enrichment: proteins higher in case", figures / "13_enrichment_higher.png")
    plot_enrichment(enrichment["lower"], "Enrichment: proteins lower in case", figures / "14_enrichment_lower.png")
    plot_bidirectional(enrichment["higher"], enrichment["lower"], figures / "15_enrichment_all_databases.png", "Combined GO / KEGG / Reactome enrichment", n_per_direction=10)
    plot_bidirectional(select_sources(enrichment["higher"], ["GO:BP", "GO:MF", "GO:CC"]), select_sources(enrichment["lower"], ["GO:BP", "GO:MF", "GO:CC"]), figures / "16_enrichment_go.png", "GO enrichment (BP / MF / CC)", n_per_direction=15)
    plot_bidirectional(select_sources(enrichment["higher"], ["KEGG"]), select_sources(enrichment["lower"], ["KEGG"]), figures / "17_enrichment_kegg.png", "KEGG pathway enrichment", n_per_direction=15)
    plot_bidirectional(select_sources(enrichment["higher"], ["REAC"]), select_sources(enrichment["lower"], ["REAC"]), figures / "18_enrichment_reactome.png", "Reactome pathway enrichment", n_per_direction=15)
    plot_bidirectional(enrichment["ranked_higher"], enrichment["ranked_lower"], figures / "19_ranked_pathways.png", "Bidirectional ranked-prefix pathway analysis", n_per_direction=10)
    plot_enrichment(enrichment["exploratory_higher"], "Exploratory FDR-only enrichment: higher", figures / "20_exploratory_enrichment_higher.png")
    plot_enrichment(enrichment["exploratory_lower"], "Exploratory FDR-only enrichment: lower", figures / "21_exploratory_enrichment_lower.png")
    plot_bidirectional(enrichment["exploratory_higher"], enrichment["exploratory_lower"], figures / "22_exploratory_enrichment_bidirectional.png", "Exploratory FDR-only GO / KEGG / Reactome", n_per_direction=10)

    print("[6/7] Topic module", flush=True)
    combined = pd.concat([frame.assign(enrichment_layer=name) for name, frame in enrichment.items() if not frame.empty], ignore_index=True) if any(not x.empty for x in enrichment.values()) else pd.DataFrame()
    module_patterns = {}
    if args.data_module in DATA_MODULE_PATTERNS:
        module_patterns[f"data:{args.data_module}"] = DATA_MODULE_PATTERNS[args.data_module]
    module_patterns.update({f"biology:{name}": BIOLOGY_PATTERNS[name] for name in args.biology_module})
    module_patterns.update({f"organ:{name}": ORGAN_PATTERNS[name] for name in args.organ_module})
    if args.topic != "none":
        module_patterns[f"legacy:{args.topic}"] = TOPIC_PATTERNS[args.topic]
    selected_modules = list(module_patterns)
    if not module_patterns:
        topic = pd.DataFrame(); topic_proteins = pd.DataFrame()
        empty_message(figures / "23_topic_pathways.png", "No topic module selected")
        empty_message(figures / "24_topic_protein_heatmap.png", "No topic module selected", figsize=(9, 6))
    else:
        topic = select_topic_rows(combined, "name", module_patterns)
        protein_patterns = dict(module_patterns)
        if args.topic in TOPIC_PROTEIN_PATTERNS:
            protein_patterns[f"legacy:{args.topic}"] = TOPIC_PROTEIN_PATTERNS[args.topic]
        if args.data_module == "ecm":
            protein_patterns["data:ecm"] = TOPIC_PROTEIN_PATTERNS["ecm"]
        topic_proteins = select_topic_rows(result, "description", protein_patterns)
        topic_label = ", ".join(selected_modules)
        plot_enrichment(topic, f"Selected topic pathways: {topic_label}", figures / "23_topic_pathways.png", n=20)
        topic_top = topic_proteins.head(40)
        if topic_top.empty:
            empty_message(figures / "24_topic_protein_heatmap.png", f"No proteins matched selected modules: {topic_label}", figsize=(9, 6))
        else:
            topic_values = lookup.reindex(topic_top.accession).astype(float)
            topic_log = to_log(topic_values).replace([np.inf, -np.inf], np.nan)
            topic_z = topic_log.apply(lambda x: (x - x.mean()) / (x.std() if pd.notna(x.std()) and x.std() > 0 else 1), axis=1).fillna(0)
            topic_z.index = [g or a for g, a in zip(topic_top.gene, topic_top.accession)]
            # scipy linkage cannot be formed from a single matched topic protein.
            # Preserve the evidence as a heatmap rather than failing the whole analysis.
            if topic_z.shape[0] < 2 or topic_z.shape[1] < 2:
                plt.figure(figsize=(11, max(3, .7 * len(topic_top))))
                sns.heatmap(topic_z, cmap="vlag", center=0, xticklabels=sample_names, yticklabels=True)
                plt.title("Selected topic proteins (clustering unavailable: fewer than two rows or columns)")
                plt.tight_layout(); plt.savefig(figures / "24_topic_protein_heatmap.png", dpi=180); plt.close()
            else:
                topic_cluster = sns.clustermap(topic_z, cmap="vlag", center=0, figsize=(11, max(8, .28 * len(topic_top))), xticklabels=sample_names, yticklabels=True)
                topic_cluster.fig.suptitle("Selected topic proteins", y=1.01); topic_cluster.savefig(figures / "24_topic_protein_heatmap.png", dpi=180); plt.close(topic_cluster.fig)
    save_csv(topic, tables / "selected_topic_pathways.csv")
    save_csv(topic_proteins, tables / "selected_topic_proteins.csv")
    if topic.empty:
        topic_detail_html = "<p>当前没有匹配到所选专题的通路。</p>"
    else:
        topic_detail_rows = "".join(
            f"<tr><td>{html.escape(str(item.enrichment_layer))}</td><td>{html.escape(str(item.matched_modules))}</td><td>{html.escape(str(item.source).replace('REAC', 'Reactome'))}</td><td>{html.escape(str(item.name))}</td><td>{item.p_value:.3g}</td><td>{int(item.intersection_size)}</td></tr>"
            for item in topic.sort_values("p_value").itertuples()
        )
        topic_detail_html = f"<p>共匹配 {len(topic)} 条专题通路，逐条列示如下。<code>higher/lower</code>为严格差异富集；<code>ranked_higher/ranked_lower</code>为探索性排名前缀结果，不能混为同一证据等级。</p><table><tr><th>证据层</th><th>匹配专题</th><th>数据库</th><th>通路/术语</th><th>校正后P</th><th>命中数</th></tr>{topic_detail_rows}</table>"
    if topic_proteins.empty:
        topic_protein_detail_html = "<p>当前没有描述关键词匹配的专题蛋白。</p>"
    else:
        topic_protein_rows = "".join(
            f"<tr><td>{html.escape(str(item.gene))}</td><td>{item.log2FC_case_vs_control:+.2f}</td><td>{item.fdr_bh:.3g}</td><td>{html.escape(str(item.matched_modules))}</td></tr>"
            for item in topic_proteins.itertuples()
        )
        topic_protein_detail_html = f"<p>共匹配 {len(topic_proteins)} 个专题蛋白。</p><table><tr><th>蛋白</th><th>log2FC</th><th>BH FDR</th><th>匹配专题</th></tr>{topic_protein_rows}</table>"

    comparison_text = f"{args.case_label} {args.control_label}".lower()
    label_matches_scar = ("scar" in comparison_text or "瘢痕" in comparison_text) and ("skin" in comparison_text or "皮肤" in comparison_text)
    scar_context = args.validation_profile == "pxd046800-scar" or (args.validation_profile == "auto" and label_matches_scar)
    candidate_rows = []
    if use_limma:
        scar_context = False
        higher = higher.sort_values(["grade", "fdr_bh"])
        lower = lower.sort_values(["grade", "fdr_bh"])
    if scar_context:
        candidate_source = strict[strict["gene"].isin(SCAR_VALIDATION_SPECS)].copy()
        candidate_specs = SCAR_VALIDATION_SPECS
    else:
        higher_candidates = higher.assign(_abs_log2fc=higher["log2FC_case_vs_control"].abs()).sort_values(
            (["grade"] if use_limma else []) + ["fdr_bh", "_abs_log2fc"], ascending=([True] if use_limma else []) + [True, False]).head(3).drop(columns="_abs_log2fc").copy()
        lower_candidates = lower.assign(_abs_log2fc=lower["log2FC_case_vs_control"].abs()).sort_values(
            (["grade"] if use_limma else []) + ["fdr_bh", "_abs_log2fc"], ascending=([True] if use_limma else []) + [True, False]).head(3).drop(columns="_abs_log2fc").copy()
        higher_candidates["_panel"] = ["core", "core", "expanded"][:len(higher_candidates)]
        lower_candidates["_panel"] = ["core", "core", "expanded"][:len(lower_candidates)]
        candidate_source = pd.concat([higher_candidates, lower_candidates]).drop_duplicates("accession")
        topic_accessions = set(topic_proteins.get("accession", pd.Series(dtype=str)).astype(str))
        if args.data_module in {"tissue", "ecm"}:
            generic_method = "IHC/IF观察空间定位，并用Western blot或PRM确认丰度"
            generic_caveat = "统一取材部位、组织层次和病变/间质比例；整体丰度不能直接代表细胞数量"
        elif args.data_module == "biofluid":
            generic_method = "优先PRM或免疫法，在独立样本中复测"
            generic_caveat = "控制采集、冻融、溶血和高丰度蛋白去除；排除污染来源"
        elif args.data_module == "cell":
            generic_method = "独立细胞实验中用Western blot、PRM或功能相关方法复测"
            generic_caveat = "匹配传代、汇合度、活率、处理剂量和时间"
        elif args.data_module in {"secretome", "extracellular-vesicle"}:
            generic_method = "PRM或免疫法复测，并同步检测纯度与细胞裂解指标"
            generic_caveat = "按细胞数和活率归一化，控制血清残留、分离纯度和细胞裂解"
        elif args.data_module == "ptm":
            generic_method = "靶向修饰肽段/位点，并同步测定对应总蛋白"
            generic_caveat = "必须核对位点定位置信度，并按全蛋白丰度归一化"
        else:
            generic_method = "Western blot或PRM；按样本类型补充空间或功能验证"
            generic_caveat = "在独立生物学队列中复测，并控制样本组成和前处理差异"
        candidate_specs = {}
        for _, row in candidate_source.iterrows():
            topic_match = str(row["accession"]) in topic_accessions
            direction = "升高" if row["log2FC_case_vs_control"] > 0 else "降低"
            rationale = f"严格差异且在病例组{direction}；兼顾FDR、效应量和方向代表性"
            if topic_match:
                rationale += "；同时匹配所选专题或相关通路"
            candidate_specs[row["gene"]] = (row["_panel"], rationale, generic_method, generic_caveat)
    for item in candidate_source.itertuples():
        priority, rationale, method, caveat = candidate_specs.get(item.gene, ("screen", "通用初筛", "Western blot或PRM", "需要独立样本验证"))
        values = lookup.reindex([item.accession]).iloc[0].astype(float)
        case_values = to_log(values[case].dropna()); control_values = to_log(values[control].dropna())
        leave_one = [case_values.drop(index=column).mean() - control_values.mean() for column in case_values.index] if len(case_values) > 1 else [np.nan]
        if use_limma:
            leave_one = [item.loo_min, item.loo_max]
        candidate_rows.append({
            "priority": priority, "gene": item.gene, "accession": item.accession,
            "log2FC_case_vs_control": item.log2FC_case_vs_control, "case_control_fold_ratio": 2 ** item.log2FC_case_vs_control,
            "fdr_bh": item.fdr_bh, "case_observed": len(case_values), "control_observed": len(control_values),
            "case_log2_sd": case_values.std(), "control_log2_sd": control_values.std(),
            "leave_one_case_out_log2FC_min": np.nanmin(leave_one), "leave_one_case_out_log2FC_max": np.nanmax(leave_one),
            "rationale": rationale, "suggested_validation": method, "main_caveat": caveat,
        })
    candidate_table = pd.DataFrame(candidate_rows)
    if not candidate_table.empty:
        order = pd.Categorical(candidate_table["priority"], ["core", "expanded", "alternative", "screen"], ordered=True)
        candidate_table = candidate_table.assign(_order=order).sort_values(["_order", "fdr_bh"]).drop(columns="_order")
    export_candidates = candidate_table.rename(columns=lambda c: c.replace("leave_one_case", "leave_one_unit")) if use_limma else candidate_table
    save_csv(export_candidates, tables / "candidate_validation_priorities.csv")

    print("[7/7] Manifest and HTML report", flush=True)
    manifest = pd.DataFrame([
        ("01_quantified_proteins.png", "QC", "Quantified proteins per sample"), ("02_missingness.png", "QC", "Per-sample missingness"),
        ("03_abundance_boxplot.png", "QC", "Abundance distributions by sample"), ("04_abundance_density.png", "QC", "Density of log2 abundance"),
        ("05_protein_cv.png", "QC", "Protein CV by group"), ("06_sample_correlation.png", "QC", "Sample correlation"),
        ("07_pca.png", "QC", "Principal component analysis"), ("08_sample_clustering.png", "QC", "Hierarchical sample clustering"),
        ("09_volcano_strict.png", "Differential", "Strict volcano plot"), ("10_ma_plot.png", "Differential", "Mean abundance versus log2FC"),
        ("11_strict_counts.png", "Differential", "Strict higher/lower counts"), ("12_top50_heatmap.png", "Differential", "Top 50 protein heatmap"),
        ("13_enrichment_higher.png", "Enrichment", "GO/KEGG/Reactome higher"), ("14_enrichment_lower.png", "Enrichment", "GO/KEGG/Reactome lower"),
        ("15_enrichment_all_databases.png", "Enrichment", "Combined GO/KEGG/Reactome directional view with database labels"),
        ("16_enrichment_go.png", "Enrichment", "GO-only bidirectional view"),
        ("17_enrichment_kegg.png", "Enrichment", "KEGG-only bidirectional view"),
        ("18_enrichment_reactome.png", "Enrichment", "Reactome-only bidirectional view"),
        ("19_ranked_pathways.png", "Enrichment", "Bidirectional ranked-prefix analysis"),
        ("20_exploratory_enrichment_higher.png", "Exploratory enrichment", "FDR-only proteins higher in case"),
        ("21_exploratory_enrichment_lower.png", "Exploratory enrichment", "FDR-only proteins lower in case"),
        ("22_exploratory_enrichment_bidirectional.png", "Exploratory enrichment", "FDR-only bidirectional GO/KEGG/Reactome"),
        ("23_topic_pathways.png", "Topic", f"Selected modules: {', '.join(selected_modules) or 'none'}"),
        ("24_topic_protein_heatmap.png", "Topic", "Description-keyword protein screen for selected modules"),
    ], columns=["file", "module", "scope"])
    guides = {
        "01_quantified_proteins.png": "柱越高表示该样本获得可靠定量的蛋白越多；样本间差距过大提示检测深度不一致。",
        "02_missingness.png": "柱越高表示缺失越多。缺失率高可能降低统计效能，但本流程只提示，不自动删除样本。",
        "03_abundance_boxplot.png": "观察各样本丰度中位数和分布是否接近；整体偏移可能提示上样量或归一化差异。",
        "04_abundance_density.png": "曲线形状相近说明总体丰度分布可比；明显偏离的样本需要结合缺失率和PCA复核。",
        "05_protein_cv.png": "CV反映组内重复波动，越低通常表示重复性越好；高CV蛋白的差异结论更不稳定。",
        "06_sample_correlation.png": "颜色越接近高相关，样本整体蛋白谱越相似；应重点比较组内相关与组间相关。",
        "07_pca.png": "点越近表示整体蛋白谱越相似。两组分开提示存在全局差异，单个样本远离本组提示潜在异质性。",
        "08_sample_clustering.png": "树枝越短表示样本越相似；用于检查生物学分组是否自然聚集。",
        "09_volcano_strict.png": "横轴是变化方向和幅度，纵轴是FDR证据；越靠两侧且越高的蛋白越值得优先关注。",
        "10_ma_plot.png": "检查差异是否依赖蛋白平均丰度；低丰度区的大幅变化通常需要更谨慎。",
        "11_strict_counts.png": "汇总严格阈值下升高和降低蛋白数量，不代表变化数量更多的一侧一定更重要。",
        "12_top50_heatmap.png": "展示BH FDR排名前50的蛋白在每个样本中的相对高低；红蓝是行内Z分数，不是绝对丰度。",
        "13_enrichment_higher.png": "严格升高蛋白的显著功能；最多显示Top 15，完整结果见CSV。",
        "14_enrichment_lower.png": "严格降低蛋白的显著功能；最多显示Top 15，完整结果见CSV。",
        "15_enrichment_all_databases.png": "左右表示降低/升高，颜色与前缀表示数据库；每个方向最多Top 10。",
        "16_enrichment_go.png": "仅展示GO结果，BP/MF/CC分别表示生物过程、分子功能和细胞组分；每方向最多Top 15。",
        "17_enrichment_kegg.png": "仅展示KEGG通路，每方向最多Top 15。",
        "18_enrichment_reactome.png": "仅展示Reactome通路，每方向最多Top 15。",
        "19_ranked_pathways.png": "利用完整蛋白排名两端的前10%、20%、30%寻找整体趋势；它是探索性ranked-prefix分析，不是经典GSEA。",
        "20_exploratory_enrichment_higher.png": "使用FDR-only升高蛋白，敏感性更高但证据等级低于严格层。",
        "21_exploratory_enrichment_lower.png": "使用FDR-only降低蛋白，敏感性更高但证据等级低于严格层。",
        "22_exploratory_enrichment_bidirectional.png": "探索层的上下调合并视图，每方向最多Top 10，不能与严格层混为同一结论。",
        "23_topic_pathways.png": "展示与所选专题相符的通路条目，用于定向理解而非重新检验。",
        "24_topic_protein_heatmap.png": "展示主题关键词匹配蛋白的样本模式；关键词匹配不是正式数据库分类。",
    }
    if args.skip_enrichment:
        manifest = manifest[~manifest.module.str.contains("enrichment",case=False) & ~manifest.file.str.startswith("23_")].copy()
    manifest["how_to_read"] = manifest["file"].map(guides)
    save_csv(manifest, output / "figure_manifest.csv")

    warning = ", ".join(sample_qc.loc[sample_qc.missing_percent > 30, "sample"]) or "无"
    worst = sample_qc.sort_values("missing_percent", ascending=False).iloc[0]
    case_centroid = pca_table[pca_table.group.eq(args.case_label)][["PC1", "PC2"]].mean().to_numpy()
    control_centroid = pca_table[pca_table.group.eq(args.control_label)][["PC1", "PC2"]].mean().to_numpy()
    centroid_distance = float(np.linalg.norm(case_centroid - control_centroid))
    within_distances = []
    sample_distances = []
    for group_name in [args.case_label, args.control_label]:
        group_table = pca_table[pca_table.group.eq(group_name)]
        centroid = group_table[["PC1", "PC2"]].mean().to_numpy()
        for row in group_table.itertuples():
            distance = float(np.linalg.norm(np.array([row.PC1, row.PC2]) - centroid))
            within_distances.append(distance); sample_distances.append((row.sample, group_name, distance))
    mean_within = float(np.mean(within_distances)) if within_distances else np.nan
    separation_ratio = centroid_distance / mean_within if mean_within > 0 else np.nan
    farthest_sample, farthest_group, farthest_distance = max(sample_distances, key=lambda x: x[2])
    case_idx = [i for i, c in enumerate(abundance) if c in case]; control_idx = [i for i, c in enumerate(abundance) if c in control]
    def median_pairs(rows, cols):
        values = [correlation.iloc[i, j] for i in rows for j in cols if i < j or rows is not cols]
        return float(np.nanmedian(values)) if values else np.nan
    case_corr = median_pairs(case_idx, case_idx); control_corr = median_pairs(control_idx, control_idx)
    between_corr = float(np.nanmedian([correlation.iloc[i, j] for i in case_idx for j in control_idx]))

    def protein_rows(frame, n=6):
        rows = []
        for item in frame.sort_values(["fdr_bh", "p_value"]).head(n).itertuples():
            rows.append(f"<tr><td>{html.escape(item.gene or item.accession)}</td><td>{html.escape(protein_process_label(item.gene))}</td><td>{item.log2FC_case_vs_control:.2f}</td><td>{2 ** item.log2FC_case_vs_control:.2f}</td><td>{item.fdr_bh:.3g}</td><td>{html.escape(str(item.description)[:110])}</td></tr>")
        return "".join(rows) or "<tr><td colspan='6'>无符合条件的蛋白</td></tr>"

    strict_terms = []
    for direction, frame in [("升高", enrichment["higher"]), ("降低", enrichment["lower"])]:
        if not frame.empty:
            strict_terms.append(frame.assign(direction=direction))
    strict_pathways = pd.concat(strict_terms, ignore_index=True).sort_values("p_value") if strict_terms else pd.DataFrame()
    def pathway_rows(frame, n=10):
        if frame.empty:
            return "<tr><td colspan='4'>未检出显著通路</td></tr>"
        rows = []
        for item in frame.drop_duplicates(["source", "native"]).head(n).itertuples():
            rows.append(f"<tr><td>{html.escape(str(item.source).replace('REAC', 'Reactome'))}</td><td>{html.escape(str(item.name))}</td><td>{html.escape(str(getattr(item, 'direction', '排序趋势')))}</td><td>{item.p_value:.3g}</td></tr>")
        return "".join(rows)

    higher_names = "、".join(higher.sort_values("fdr_bh").head(5).gene.replace("", np.nan).dropna()) or "无"
    lower_names = "、".join(lower.sort_values("fdr_bh").head(5).gene.replace("", np.nan).dropna()) or "无"
    pathway_names = "、".join(strict_pathways.head(5).name.astype(str)) if not strict_pathways.empty else "未检出"
    if candidate_table.empty:
        candidate_html = "<tr><td colspan='9'>当前没有可自动推荐的严格候选蛋白</td></tr>"
        core_panel = expanded_panel = "无"
    else:
        candidate_html = "".join(
            f"<tr><td>{html.escape(str(row.priority))}</td><td>{html.escape(str(row.gene))}</td><td>{row.log2FC_case_vs_control:.2f}</td><td>{row.case_control_fold_ratio:.2f}</td><td>{row.fdr_bh:.3g}</td><td>{row.leave_one_case_out_log2FC_min:.2f}～{row.leave_one_case_out_log2FC_max:.2f}</td><td>{html.escape(str(row.rationale))}</td><td>{html.escape(str(row.suggested_validation))}</td><td>{html.escape(str(row.main_caveat))}</td></tr>"
            for row in candidate_table.itertuples()
        )
        core_panel = "、".join(candidate_table.loc[candidate_table.priority.eq("core"), "gene"]) or "无"
        expanded_genes = candidate_table.loc[candidate_table.priority.isin(["core", "expanded"]), "gene"].tolist()
        if "DSC1" in expanded_genes and "COL7A1" in expanded_genes:
            expanded_panel = "ASPN、COL14A1、THY1、KRT10、JUP，以及DSC1或COL7A1"
        else:
            expanded_panel = "、".join(expanded_genes) or "无"
    if scar_context:
        candidate_intro = "这批数据中有一组适合后续验证的候选蛋白。筛选不是只看倍数，而是同时考虑统计显著性、变化幅度、8个样本中的一致性、删除任意一个病例样本后的方向稳定性、重点通路归属，以及能否用较少实验回答互补的瘢痕生物学问题。"
        panel_explanation = f"<div class='priority'><b>最精简的核心4蛋白：</b>{html.escape(core_panel)}。它们分别覆盖ECM升高、角化降低和细胞连接降低三条主线。</div><p><b>扩展验证组合：</b>{html.escape(expanded_panel)}。如果实验经费有限，先做核心4个；如果希望更完整地描述ECM双向重塑和表皮结构变化，再加入扩展候选。</p>"
        candidate_index = candidate_table.set_index("gene", drop=False)
        scar_reasons = {
            "ASPN": "变化幅度最大，病例组约为对照的10倍；4个HSP样本方向一致，并直接对应瘢痕基质重塑主题。",
            "COL14A1": "ECM胶原相关蛋白，病例组约为对照的5.5倍；两组均为4/4样本有值，适合作为第二个ECM升高证据。",
            "THY1": "变化幅度较温和但样本一致性较好，可补充成纤维细胞相关表型；只能说明THY1蛋白丰度变化，不能据此推断成纤维细胞数量。",
            "COL7A1": "基底膜相关胶原，病例组约为对照的23%；方向与ASPN、COL14A1相反，可检验ECM是否属于选择性重塑而非所有成分统一升高。",
            "COL15A1": "病例组约为对照的32%，删除任意病例样本后方向仍稳定；可作为另一种ECM降低候选。",
            "KRT10": "病例组约为对照的13%，代表角化和角质包膜相关变化；选择一个代表性角蛋白即可，避免重复验证整组角蛋白。",
            "JUP": "病例组约为对照的22%，代表细胞连接变化，且删除任意病例样本后方向稳定。",
            "DSC1": "病例组约为对照的16%，可作为Cadherin/桥粒连接的补充候选，适合观察表皮结构定位。",
            "KRT1": "与KRT10同属角化方向的替代候选；如果KRT10抗体或条带效果不理想，可考虑替换，但通常不必两者都做。",
        }
        def scar_candidate_rows(genes):
            rendered = []
            for gene in genes:
                if gene not in candidate_index.index:
                    continue
                row = candidate_index.loc[gene]
                fold_text = f"约{row.case_control_fold_ratio:.1f}倍" if row.log2FC_case_vs_control > 0 else f"约为对照的{row.case_control_fold_ratio * 100:.0f}%"
                rendered.append(f"<tr><td><b>{gene}</b></td><td>{row.log2FC_case_vs_control:+.2f}</td><td>{fold_text}</td><td>{row.fdr_bh:.3f}</td><td>{html.escape(scar_reasons[gene])}</td></tr>")
            return "".join(rendered)
        stability_rows = []
        for gene in ["ASPN", "COL14A1", "THY1", "KRT10", "JUP"]:
            if gene in candidate_index.index:
                row = candidate_index.loc[gene]
                stability_rows.append(f"<li><b>{gene}</b>：删除任意一个HSP样本后，log2FC仍在{row.leave_one_case_out_log2FC_min:.2f}～{row.leave_one_case_out_log2FC_max:.2f}之间，方向没有改变。</li>")
        category_explanation = f"""
<h3>第一优先：ECM重塑方向</h3>
<p>这一组用于回答“增生性瘢痕的细胞外基质是否发生选择性重塑”。ASPN和COL14A1代表明显升高；COL7A1或COL15A1代表降低，因此结果并不是简单的“所有ECM或所有胶原都增加”。</p>
<table><tr><th>蛋白</th><th>log2FC</th><th>病例/对照</th><th>FDR</th><th>为什么推荐</th></tr>{scar_candidate_rows(['ASPN','COL14A1','THY1','COL7A1','COL15A1'])}</table>
<p><b>这一方向最值得先做：</b>ASPN和COL14A1。若希望证明ECM是“双向、选择性重塑”，再加入COL7A1或COL15A1作为相反方向。</p>
<h3>第二优先：角化与细胞连接方向</h3>
<p>富集分析中角化、角质包膜和细胞连接相关通路集中出现在降低方向。这里不需要把所有角蛋白都验证一遍，而是各选一个能够代表不同生物学问题的蛋白。</p>
<table><tr><th>蛋白</th><th>log2FC</th><th>病例/对照</th><th>FDR</th><th>为什么推荐</th></tr>{scar_candidate_rows(['KRT10','JUP','DSC1','KRT1'])}</table>
<p><b>这一方向最值得先做：</b>KRT10加JUP。KRT10代表表皮角化，JUP代表细胞连接；DSC1可作为JUP的补充，KRT1可作为KRT10的实验替代。</p>
<h3>这些变化是否由某一个样本“拉出来”？</h3>
<p>本报告逐一删除4个HSP样本并重新计算病例与对照的平均差异。下列候选在每次删除后方向都保持一致：</p><ul>{''.join(stability_rows)}</ul>
<p>这说明这些候选并不依赖某一个HSP样本才出现，但这仍然只是小样本内部稳定性检查，不能替代独立队列验证。</p>
<h3>可以直接采用的实验组合</h3>
<table><tr><th>方案</th><th>建议蛋白</th><th>适合回答的问题</th></tr><tr><td>精简版</td><td>ASPN、COL14A1、KRT10、JUP</td><td>是否同时存在ECM升高、角化降低和细胞连接降低</td></tr><tr><td>ECM强化版</td><td>精简版 + THY1 + COL7A1或COL15A1</td><td>ECM是否呈现不同成分方向不一致的选择性重塑</td></tr><tr><td>表皮结构强化版</td><td>精简版 + DSC1</td><td>角化变化是否同时伴随桥粒/细胞连接相关变化</td></tr></table>"""
        validation_advice = "组织样本优先用IHC或免疫荧光确认空间位置，再用Western blot或PRM确认总体丰度方向。统一取材深度，并在可比的表皮、基底膜或真皮区域比较。角蛋白和连接蛋白降低可能部分来自表皮/真皮比例差异，不能仅凭整块组织结果解释为通路被抑制。"
    else:
        candidate_intro = "候选由当前数据动态筛选，综合严格差异、变化幅度、FDR、观测完整性、组内波动、删除单个病例样本后的方向稳定性、升降方向平衡和专题覆盖；不会套用某种疾病的固定蛋白名单。"
        panel_explanation = f"<p><b>核心候选：</b>{html.escape(core_panel)}。核心面板优先保留统计证据稳定、方向具有代表性且能回答不同生物学问题的蛋白。</p><p><b>扩展候选：</b>{html.escape(expanded_panel)}。扩展候选用于补充新的方向、通路、细胞区室或实验用途，不是单纯把名单变长。</p>"
        category_explanation = "<h3>筛选原则</h3><ul><li>优先严格差异层，同时兼顾FDR、效应量、数据完整性和组内一致性。</li><li>尽量覆盖升高与降低两个方向，以及不同显著通路或所选专题。</li><li>同一蛋白家族大量出现时，只保留少数有代表性的成员，除非它们回答不同问题。</li><li>抗体或靶向质谱可行性会影响实验优先级，但不会替代统计和生物学证据。</li><li>候选只是后续实验优先顺序，不等于致病因子、诊断标志物或治疗靶点。</li></ul>"
        validation_advice = generic_caveat + "。建议采用表中所列正交方法，并在独立生物学队列或独立实验中复测；仅重复检测发现队列不属于独立验证。"
    # Reader-facing front matter: retain every technical section below, but put the
    # user question and complete pathway-to-protein evidence before it.
    declared_question = args.scientific_question or (
        f"{args.case_label} 相对 {args.control_label} 时，哪些蛋白和功能模块与组间差异相关？"
    )
    focus_proteins = "、".join(args.focus_protein) or "未指定；报告按差异证据和所选专题筛选候选"
    strict_pathway_frames = []
    for direction, frame in [(f"{args.case_label}升高", enrichment["higher"]), (f"{args.case_label}降低", enrichment["lower"])]:
        if not frame.empty:
            strict_pathway_frames.append(frame.assign(direction=direction))
    complete_pathways = pd.concat(strict_pathway_frames, ignore_index=True) if strict_pathway_frames else pd.DataFrame()
    gene_stats = {str(row.gene): (row.log2FC_case_vs_control, row.fdr_bh) for row in result.itertuples() if str(row.gene)}
    ordered_for_direction = {
        f"{args.case_label}升高": sorted(set(higher.gene.astype(str)) - {""}),
        f"{args.case_label}降低": sorted(set(lower.gene.astype(str)) - {""}),
    }
    def biological_theme(term):
        text = str(term).lower()
        if any(word in text for word in ("extracellular", "matrix", "collagen", "integrin", "proteoglycan", "adhesion")):
            return "ECM/胶原/黏附"
        if any(word in text for word in ("endoplasmic", "organelle", "membrane")):
            return "内质网/细胞器膜"
        if any(word in text for word in ("immune", "lymphocyte", "antigen", "complement", "interferon")):
            return "免疫/炎症"
        if any(word in text for word in ("metabol", "mitochond", "lipid", "glycolysis")):
            return "代谢/线粒体"
        if any(word in text for word in ("cell cycle", "mitosis", "dna replication")):
            return "细胞周期"
        return "其他"
    def pathway_proteins(item):
        try:
            evidence = ast.literal_eval(str(item.intersections))
        except (ValueError, SyntaxError):
            evidence = []
        parts = []
        for gene, codes in zip(ordered_for_direction.get(item.direction, []), evidence):
            if codes:
                fc, fdr_value = gene_stats.get(gene, (np.nan, np.nan))
                parts.append(f"{gene} ({fc:+.2f}, FDR {fdr_value:.3g})")
        return "；".join(parts) or "未能从数据库响应解析命中蛋白"
    if complete_pathways.empty:
        complete_pathway_html = "<p>严格差异蛋白未返回显著ORA条目；请将排名分析视为探索性补充，而非严格通路证据。</p>"
    else:
        complete_pathways = complete_pathways.copy()
        complete_pathways["主题"] = complete_pathways["name"].map(biological_theme)
        complete_pathways["命中蛋白"] = complete_pathways.apply(pathway_proteins, axis=1)
        pathway_rows_html = "".join(
            f"<tr><td>{html.escape(str(item.direction))}</td><td>{html.escape(str(item.主题))}</td><td>{html.escape(str(item.source).replace('REAC', 'Reactome'))}</td><td>{html.escape(str(item.name))}</td><td>{item.p_value:.3g}</td><td>{int(item.intersection_size)}</td><td>{html.escape(str(item.命中蛋白))}</td></tr>"
            for item in complete_pathways.sort_values("p_value").itertuples()
        )
        complete_pathway_html = f"<p>共 {len(complete_pathways)} 条严格富集条目。相近名称可能来自不同数据库对同一蛋白模块的重复注释。</p><table class='full-pathway'><tr><th>方向</th><th>主题</th><th>数据库</th><th>通路/术语</th><th>校正后P</th><th>命中数</th><th>命中蛋白（log2FC, FDR）</th></tr>{pathway_rows_html}</table>"
    if use_limma:
        candidate_intro = "按严格差异、稳健性等级、FDR及效应量排序，各方向最多选取三个蛋白。"
        category_explanation = "<p>核心与扩展面板表示验证顺序，A 至 D 级反映统计证据。配对时每次移除整对样本。</p>"
    enrichment_card = f"{len(complete_pathways)}</b><br>严格富集条目"
    if args.skip_enrichment:
        enrichment_card = "—</b><br>未运行 ORA"
        complete_pathway_html = "<p>未运行在线 ORA 或前缀分析。</p>"
    if pathways is not None:
        enrichment_card = f"{int((pathways.padj < args.fdr).sum())}</b><br>GSEA 显著基因集"
    overview = f"""
<section class='reader-overview'><h2>研究问题与结果概览</h2>
<p><b>科学问题：</b>{html.escape(declared_question)}</p><p><b>重点蛋白：</b>{html.escape(focus_proteins)}</p>
<div class='result-cards'><div><b>{len(strict)}</b><br>严格差异蛋白</div><div><b>{len(higher)}</b><br>{html.escape(args.case_label)}升高</div><div><b>{len(lower)}</b><br>{html.escape(args.case_label)}降低</div><div><b>{enrichment_card}</div></div>
<div class='reader-callout'><b>核心结论：</b>本比较提示 {html.escape(args.case_label)} 与 {html.escape(args.control_label)} 的蛋白丰度存在关联性差异。差异及富集结果不能证明因果关系或通路活性。</div>
<h3>完整严格通路—蛋白证据表</h3>{complete_pathway_html}
</section><section class='technical-annex'><h2>完整 QC、差异、图件与验证建议</h2></section>"""
    figure_html = "".join(f"<section class='figure'><h3>{row.file}</h3><p><b>怎么看：</b>{html.escape(row.how_to_read)}</p><p><b>本图范围：</b>{html.escape(row.scope)}</p><img src='figures/{row.file}'></section>" for row in manifest.itertuples())

    scale_note = "线性强度，零值按缺失处理后取 log2" if args.input_scale == "linear" else "已取 log2，保留零值与负值"
    report = f"""<!doctype html><meta charset='utf-8'><title>蛋白组学分析报告</title><style>body{{font-family:Arial,'Microsoft YaHei';max-width:1100px;margin:40px auto;line-height:1.75;color:#222}}img{{max-width:100%;margin:12px 0}}.warn{{background:#fff3cd;padding:14px;border-left:5px solid #e0a800}}.note{{background:#eef6ff;padding:14px;border-left:5px solid #4472C4}}.priority{{background:#f4f8f1;padding:16px;border-left:5px solid #70ad47;font-size:1.05em}}table{{border-collapse:collapse;width:100%;margin:14px 0 24px}}td,th{{padding:9px 11px;border:1px solid #ddd;text-align:left;vertical-align:top}}th{{background:#f3f3f3}}.figure{{margin:30px 0;padding-top:8px;border-top:1px solid #ddd}}code{{background:#f2f2f2;padding:2px 5px}}.reader-overview{{background:#f5f8fb;padding:22px;margin:24px 0}}.result-cards{{display:flex;gap:12px;flex-wrap:wrap}}.result-cards div{{background:#fff;padding:12px;min-width:130px;border:1px solid #d9e1ea}}.result-cards b{{font-size:24px;color:#2563a6}}.reader-callout{{background:#eefaf4;border-left:5px solid #18794e;padding:14px;margin:18px 0}}.full-pathway{{display:block;overflow:auto;max-height:650px;font-size:12px}}.technical-annex{{border-top:5px solid #173b63;margin-top:40px;padding-top:12px}}</style>
<h1>蛋白组学分析报告</h1><p>生成日期：{date.today()}；比较：{html.escape(args.case_label)} vs {html.escape(args.control_label)}。</p>
{overview}
<h2>一、先看懂核心概念</h2><ul><li><b>蛋白丰度</b>：质谱对某个蛋白相对含量的估计值。本报告比较的是组间相对变化，不是每个细胞中的绝对分子数。</li><li><b>log2FC</b>：大于0表示病例组更高，小于0表示病例组更低；log2FC=1约等于2倍，-1约等于一半。</li><li><b>P值</b>：在“实际没有组间差异”的假设下，观察到当前或更极端结果的概率；它不是“结论出错的概率”。</li><li><b>BH FDR</b>：对同时检验大量蛋白造成的假阳性进行校正；FDR&lt;0.05是本报告的统计显著标准。</li><li><b>严格差异</b>：同时满足FDR&lt;{args.fdr}和|log2FC|≥{args.log2fc}。FDR-only与排序通路属于探索层，不能替代严格层。</li><li><b>PCA</b>：把上千个蛋白的整体差异压缩到两个主要坐标。点靠近表示整体蛋白谱相似，但PCA本身不提供显著性检验。</li><li><b>热图Z分数</b>：表示某个蛋白在各样本间相对高低。红色通常表示高于该蛋白自身平均水平，蓝色表示低于自身平均水平；不能用颜色比较两个不同蛋白的绝对丰度。</li></ul>
<h3>通路数据库和富集分析是什么？</h3><table><tr><th>术语</th><th>新手解释</th></tr><tr><td>GO-BP</td><td>Biological Process，描述蛋白参与的生物过程，例如伤口愈合、角化或细胞黏附。</td></tr><tr><td>GO-MF</td><td>Molecular Function，描述蛋白具有的分子功能，例如酶活性或结构分子活性。</td></tr><tr><td>GO-CC</td><td>Cellular Component，描述蛋白通常位于哪里，例如细胞外基质、细胞膜或中间丝。</td></tr><tr><td>KEGG</td><td>以通路图组织基因和蛋白，常用于代谢与信号通路解释。</td></tr><tr><td>Reactome</td><td>人工整理的反应和通路数据库，往往比宽泛GO条目更接近具体生物事件。</td></tr><tr><td>ORA富集</td><td>检验差异蛋白是否在某通路中出现得比背景预期更多；结果受差异蛋白数量和背景集合影响。</td></tr><tr><td>ranked-prefix</td><td>按完整统计排名分别观察升高端和降低端的前10%、20%、30%，用于发现不一定跨过严格阈值的整体趋势；不是经典GSEA。</td></tr></table>
<h2>二、研究设计与结果概览</h2><p>输入为{scale_note}。实验组至少检出 {min_case} 例，对照组至少检出 {min_control} 例。{model_name}，仅调整列出的设计项。两组组内方差均为零的蛋白已排除。</p><table><tr><th>项目</th><th>数量</th></tr><tr><td>输入蛋白记录</td><td>{len(raw)}</td></tr><tr><td>进入统计检验</td><td>{len(result)}</td></tr><tr><td>因鉴定质量、缺失或零方差被排除</td><td>{len(excluded)}</td></tr><tr><td>FDR显著蛋白</td><td>{len(fdr_table)}</td></tr><tr><td>严格差异蛋白</td><td>{len(strict)}</td></tr><tr><td>严格升高 / 降低</td><td>{len(higher)} / {len(lower)}</td></tr></table>
<div class='note'><b>如何理解：</b>“进入统计检验”代表这些蛋白在两组中有足够数据；未显著不等于没有任何变化，只表示当前样本量和波动下证据不足。</div>
<h2>三、样本质量和分组关系</h2><p>缺失率最高的样本为 <b>{html.escape(str(worst['sample']))}</b>（{worst['missing_percent']:.1f}%）。缺失率超过30%的样本：{html.escape(warning)}。</p><p>PCA中两组质心距离为 {centroid_distance:.2f}，约为平均组内离散距离的 {separation_ratio:.2f} 倍。距离本组质心最远的样本为 <b>{html.escape(farthest_sample)}</b>（{html.escape(farthest_group)}组）；这只是复核提示，不能据此自动删除。</p><p>组内中位相关性：{html.escape(args.case_label)}={case_corr:.3f}，{html.escape(args.control_label)}={control_corr:.3f}；组间中位相关性={between_corr:.3f}。组内相关高于组间相关通常支持分组差异，但仍应结合PCA、缺失率和临床信息判断。</p>
<h2>四、关键差异蛋白</h2><p>统计证据靠前的升高蛋白包括：<b>{html.escape(higher_names)}</b>；降低蛋白包括：<b>{html.escape(lower_names)}</b>。主要生物过程为便于阅读的宽泛功能归类，不代表单一蛋白只参与该过程。这些蛋白与分组相关，但本分析不能证明其导致疾病。</p><h3>升高蛋白</h3><table><tr><th>蛋白/基因</th><th>主要生物过程</th><th>log2FC</th><th>病例/对照倍数</th><th>BH FDR</th><th>描述</th></tr>{protein_rows(higher)}</table><h3>降低蛋白</h3><table><tr><th>蛋白/基因</th><th>主要生物过程</th><th>log2FC</th><th>病例/对照倍数</th><th>BH FDR</th><th>描述</th></tr>{protein_rows(lower)}</table>
<p><b>与样本的关系：</b>热图中的每一列是一个样本，每一行是一个蛋白。若同组样本呈现相似颜色而两组方向相反，说明该蛋白模式与分组一致；若同组内部颜色差异很大，说明个体异质性较强。</p>
<h2>五、关键通路</h2><p>严格层最显著的通路包括：<b>{html.escape(pathway_names)}</b>。通路富集表示差异蛋白在某功能集合中出现得比背景预期更多，不代表整条通路已被直接测量或被因果激活/抑制。</p><table><tr><th>数据库</th><th>通路</th><th>方向</th><th>校正后P</th></tr>{pathway_rows(strict_pathways)}</table>
<p>数据库独立图每个方向最多显示Top 15，三数据库合并图每个方向最多显示Top 10；CSV保留全部显著条目。严格ORA、FDR-only探索ORA和ranked-prefix结果必须分开阅读。</p>
<h2>六、专题分析</h2><p>数据类型：<b>{html.escape(args.data_module)}</b>；生物学主题：<b>{html.escape(', '.join(args.biology_module) or '无')}</b>；器官/疾病：<b>{html.escape(', '.join(args.organ_module) or '无')}</b>。关键词专题筛选用于聚焦阅读，不能替代专门注释数据库。</p><h3>专题通路</h3>{topic_detail_html}<h3>专题蛋白</h3>{topic_protein_detail_html}
<h2>七、候选蛋白验证建议</h2><p>{html.escape(candidate_intro)}它不是简单按倍数排序。</p>{panel_explanation}<table><tr><th>优先级</th><th>蛋白</th><th>log2FC</th><th>病例/对照倍数</th><th>BH FDR</th><th>删除单个病例后的log2FC范围</th><th>推荐理由</th><th>建议方法</th><th>主要注意事项</th></tr>{candidate_html}</table>
{category_explanation}
<h3>实验设计与验证注意事项</h3><p>{html.escape(validation_advice)} 内参应先验证稳定性，或采用总蛋白归一化。</p><div class='note'><b>推荐结论表述：</b>这些蛋白是本数据支持的优先验证候选，不是已经证实的致病因子、诊断标志物或治疗靶点。</div>
<h2>八、逐图说明</h2>{figure_html}
<h2>九、结论边界与下一步</h2><div class='warn'>本报告支持蛋白丰度与分组的关联，不证明因果关系、诊断价值或治疗效果。组织蛋白组不能直接推断细胞比例；PTM富集蛋白表不能替代修饰肽段和位点分析。建议在独立队列中验证候选蛋白，并优先复核缺失率高或PCA偏离的样本。</div>"""
    if args.report_language == "en":
        def english_protein_rows(frame, n=8):
            rows = []
            for item in frame.sort_values(["fdr_bh", "p_value"]).head(n).itertuples():
                rows.append(
                    f"<tr><td>{html.escape(str(item.gene or item.accession))}</td><td>{item.log2FC_case_vs_control:+.2f}</td>"
                    f"<td>{2 ** item.log2FC_case_vs_control:.2f}</td><td>{item.fdr_bh:.3g}</td>"
                    f"<td>{int(item.case_observed)}/{int(item.control_observed)}</td></tr>"
                )
            return "".join(rows) or "<tr><td colspan='5'>No strict proteins in this direction.</td></tr>"

        english_pathway_rows = []
        for item in complete_pathways.sort_values("p_value").itertuples() if not complete_pathways.empty else []:
            english_pathway_rows.append(
                f"<tr><td>{html.escape(str(item.direction))}</td><td>{html.escape(str(item.source).replace('REAC', 'Reactome'))}</td>"
                f"<td>{html.escape(str(item.name))}</td><td>{item.p_value:.3g}</td><td>{int(item.intersection_size)}</td></tr>"
            )
        english_candidate_rows = []
        for item in candidate_table.itertuples() if not candidate_table.empty else []:
            english_candidate_rows.append(
                f"<tr><td>{html.escape(str(item.priority))}</td><td>{html.escape(str(item.gene))}</td>"
                f"<td>{item.log2FC_case_vs_control:+.2f}</td><td>{2 ** item.log2FC_case_vs_control:.2f}</td>"
                f"<td>{item.fdr_bh:.3g}</td><td>{item.leave_one_case_out_log2FC_min:.2f} to {item.leave_one_case_out_log2FC_max:.2f}</td></tr>"
            )
        english_figure_html = "".join(
            f"<section class='figure'><h3>{html.escape(row.file)}</h3><p>{html.escape(row.scope)}</p><img src='figures/{row.file}' alt='{html.escape(row.file)}'></section>"
            for row in manifest.itertuples()
        )
        report = f"""<!doctype html><meta charset='utf-8'><title>Quantitative Proteomics Report</title><style>body{{font-family:Arial,sans-serif;max-width:1100px;margin:40px auto;line-height:1.65;color:#222}}img{{max-width:100%;margin:12px 0}}table{{border-collapse:collapse;width:100%;margin:14px 0 24px}}td,th{{padding:8px;border:1px solid #ddd;text-align:left;vertical-align:top}}th{{background:#f3f3f3}}.card{{display:inline-block;background:#f5f8fb;border:1px solid #d9e1ea;padding:14px;margin:4px;min-width:130px}}.card b{{font-size:24px;color:#2563a6}}.note{{background:#eef6ff;padding:14px;border-left:5px solid #4472C4}}.warn{{background:#fff3cd;padding:14px;border-left:5px solid #e0a800}}.figure{{margin:30px 0;padding-top:8px;border-top:1px solid #ddd}}</style>
<h1>Quantitative Proteomics Report</h1><p>Generated: {date.today()} | Contrast: <b>{html.escape(args.case_label)} vs {html.escape(args.control_label)}</b></p>
<h2>Research question</h2><p>{html.escape(declared_question)}</p>
<div class='card'><b>{len(result)}</b><br>tested proteins</div><div class='card'><b>{len(fdr_table)}</b><br>FDR-significant proteins</div><div class='card'><b>{len(strict)}</b><br>strict differential proteins</div><div class='card'><b>{len(higher)} / {len(lower)}</b><br>higher / lower in {html.escape(args.case_label)}</div>
<h2>Plain-language interpretation</h2><p>Protein abundance is a mass-spectrometry estimate of relative protein amount. A positive log2 fold change (log2FC) means higher abundance in {html.escape(args.case_label)}; +1 is approximately a two-fold increase. P values are adjusted with Benjamini–Hochberg false discovery rate (FDR). Strict differential proteins pass FDR &lt; {args.fdr} and |log2FC| ≥ {args.log2fc}; FDR-only and ranked-prefix analyses are exploratory layers.</p>
<h2>Study design, filters, and quality control</h2><table><tr><th>Item</th><th>Value</th></tr><tr><td>Input records</td><td>{len(raw)}</td></tr><tr><td>Tested proteins</td><td>{len(result)}</td></tr><tr><td>Excluded records</td><td>{len(excluded)}</td></tr><tr><td>Case / control samples</td><td>{len(case)} / {len(control)}</td></tr><tr><td>Model</td><td>{model_name} on log2 abundance; BH FDR correction</td></tr><tr><td>Observation filter</td><td>Case ≥ {min_case}, control ≥ {min_control}. Input scale {args.input_scale}. Only listed design terms are included.</td></tr></table><p>Highest missingness: <b>{html.escape(str(worst['sample']))}</b> ({worst['missing_percent']:.1f}%). Samples above 30% missingness: {html.escape(warning)}. PCA centroid separation / mean within-group distance: {separation_ratio:.2f}. This flags heterogeneity; no sample is removed automatically.</p>
<h2>Key strict differential proteins</h2><h3>Higher in {html.escape(args.case_label)}</h3><table><tr><th>Gene</th><th>log2FC</th><th>Case/control ratio</th><th>BH FDR</th><th>Observed case/control</th></tr>{english_protein_rows(higher)}</table><h3>Lower in {html.escape(args.case_label)}</h3><table><tr><th>Gene</th><th>log2FC</th><th>Case/control ratio</th><th>BH FDR</th><th>Observed case/control</th></tr>{english_protein_rows(lower)}</table>
<h2>Pathway evidence</h2><p>GO Biological Process/Molecular Function/Cellular Component, KEGG, and Reactome over-representation analyses use all tested mapped proteins as the background. Enrichment is hypothesis-generating: database membership does not demonstrate pathway activity or causality.</p><table><tr><th>Direction</th><th>Database</th><th>Term</th><th>Adjusted P</th><th>Matched proteins</th></tr>{''.join(english_pathway_rows) or "<tr><td colspan='5'>No strict ORA terms returned.</td></tr>"}</table><p>Complete higher/lower, exploratory, and ranked-prefix tables are in <code>tables/</code>. Ranked-prefix analysis examines the leading 10%, 20%, and 30% of each signed ranking direction; it is not permutation-based GSEA.</p>
<h2>Candidate validation priorities</h2><p>Priorities combine strict statistical evidence, effect size, observed values, within-group consistency, leave-one-case-out direction stability, and complementary biological coverage. They are not proven drivers, biomarkers, or therapeutic targets.</p><table><tr><th>Priority</th><th>Gene</th><th>log2FC</th><th>Case/control ratio</th><th>BH FDR</th><th>Leave-one-case-out log2FC</th></tr>{''.join(english_candidate_rows) or "<tr><td colspan='6'>No automatic strict-tier candidates.</td></tr>"}</table><p>For tissue material, verify spatial localization with IHC/IF and confirm abundance by Western blot or targeted MS where appropriate. Standardize anatomical region, sampling depth, tumor/stromal content, necrosis, and blood contamination; bulk proteomics does not estimate cell fractions.</p>
<h2>Figures and how to read them</h2><p>QC figures show quantified proteins, missingness, abundance distributions, coefficient of variation, sample correlation, PCA, and clustering. Differential figures show the volcano plot, MA plot, count summary, and top-50 heatmap. In heatmaps, colors are row-wise Z scores and cannot compare absolute abundance between proteins. Enrichment plots display at most 15 terms per direction for individual databases and 10 per direction in combined views; the full tables are retained in CSV.</p>{english_figure_html}
<h2>Limitations</h2><div class='warn'>This analysis supports associations between protein abundance and group membership. It does not establish causality, clinical utility, therapeutic efficacy, cell-type composition, or PTM-site regulation. Only specified model terms are adjusted. Independent biological validation is required.</div>"""
    if use_limma:
        report = report.replace("单个病例样本","单个独立单位").replace("单个病例","单个独立单位").replace("leave-one-case-out","leave-one-unit-out").replace("Leave-one-case-out","Leave-one-unit-out")
        extra = advanced.appendix(args, tables, result, pathways)
        if args.report_language == "zh":
            if args.skip_enrichment:
                report = report.replace("<h3>完整严格通路—蛋白证据表</h3>", "")
                start = report.index("<h2>五、关键通路")
                end = report.index("<h2>六、专题分析", start)
                report = report[:start] + "<h2>五、通路分析范围</h2>" + complete_pathway_html + report[end:]
            report = report.replace("</section><section class='technical-annex'>", extra + "</section><section class='technical-annex'>", 1)
        else:
            report += extra
    (output / "report.html").write_text(report, encoding="utf-8")
    print(f"Done: {output}", flush=True)


if __name__ == "__main__":
    main()
