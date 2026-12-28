"""Local evidence extension for completed protein-level analyses."""
import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode
from xml.etree import ElementTree as ET

import pandas as pd

NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
VERSION = "0.6.0"


class Source:
    def __init__(self, folder, online):
        self.folder = folder
        folder.mkdir(exist_ok=True)
        self.online = online
        self.log = []

    def get(self, endpoint, params):
        url = endpoint + "?" + urlencode(params)
        path = self.folder / (hashlib.sha256(url.encode()).hexdigest() + ".txt")
        if not path.exists():
            if not self.online:
                raise ValueError("Missing offline response: " + path.name)
            time.sleep(.5)
            raw = subprocess.check_output(["curl", "-fsS", "--retry", "2", "--max-time", "55", url])
            if not raw.strip() or b"<html" in raw.lower() or b'"error":' in raw.lower():
                raise ValueError("Invalid service response")
            path.write_bytes(raw)
        data = path.read_bytes()
        self.log.append(dict(url=url, file=path.name, sha256=hashlib.sha256(data).hexdigest(),
                             utc=datetime.fromtimestamp(path.stat().st_mtime,timezone.utc).isoformat()))
        return data.decode("utf-8-sig")


def network(source, genes, taxon):
    edges = {}
    if len(genes) < 2:
        return [], []
    response = source.get("https://string-db.org/api/tsv/network", dict(
        identifiers="\r".join(genes), species=taxon, required_score=400,
        network_type="functional", add_nodes=0, caller_identity="proteomics_skill"))
    reader = csv.DictReader(io.StringIO(response), delimiter="\t")
    if not {"preferredName_A","preferredName_B","score","ncbiTaxonId"} <= set(reader.fieldnames or []):
        raise ValueError("Unexpected STRING response")
    rejected = []
    for row in reader:
        a,b = sorted([row["preferredName_A"].upper(),row["preferredName_B"].upper()])
        if a not in genes or b not in genes or str(row["ncbiTaxonId"]) != str(taxon) or a==b:
            rejected.append(row)
            continue
        score = float(row["score"])
        if not 0 <= score <= 1:
            raise ValueError("Unexpected STRING score")
        if score >= .4 and score > edges.get((a,b),{}).get("score",0):
            edges[a,b] = dict(a=a,b=b,score=score,experimental=float(row["escore"]),
                              database=float(row["dscore"]),textmining=float(row["tscore"]))
    return sorted(edges.values(),key=lambda e:-e["score"]), rejected


def search(source, term):
    data = json.loads(source.get(NCBI+"esearch.fcgi",dict(db="pubmed",term=term,
        retmode="json",retmax=5,sort="relevance",tool="proteomics_skill")))["esearchresult"]
    if data.get("warninglist",{}).get("quotedphrasesnotfound") or data.get("errorlist") or data.get("error") or data.get("warninglist",{}).get("phrasesignored"):
        raise ValueError("Invalid PubMed translation: "+str(data.get("errorlist",data.get("warninglist"))))
    count = int(data["count"])
    if count and not data["idlist"]:
        raise ValueError("Missing PubMed IDs")
    return count,data["idlist"]


def articles(source, ids):
    if not ids:
        return {}
    root = ET.fromstring(source.get(NCBI+"efetch.fcgi",dict(db="pubmed",id=",".join(ids),
                         retmode="xml",tool="proteomics_skill")))
    info = {}
    for rec in root.findall("PubmedArticle"):
        article = rec.find("MedlineCitation/Article")
        pmid = rec.findtext("MedlineCitation/PMID")
        info[pmid] = dict(pmid=pmid,title="".join(article.find("ArticleTitle").itertext()),
            journal=article.findtext("Journal/Title",""),
            year=article.findtext("Journal/JournalIssue/PubDate/Year",""),
            doi=rec.findtext(".//ArticleId[@IdType='doi']",""),
            publication_types=" | ".join(x.text or "" for x in article.findall(".//PublicationType")),
            url="https://pubmed.ncbi.nlm.nih.gov/"+pmid+"/")
    if set(ids)!=set(info):
        raise ValueError("Incomplete PubMed records")
    return info


def classify(broad, specific, grade):
    if broad is None or specific is None or specific > broad:
        return "待核查"
    if specific >= 5:
        return "已有多篇线索"
    if specific:
        return "有专题命中待核查"
    if not broad:
        return "先核查别名与覆盖"
    return "优先复核空白" if grade=="A" else "先复核统计稳定性"


def literature(source, short, disease, focus):
    evidence, records = [], []
    for gene,grade in short:
        base = f'"{gene}"[tiab] AND ({disease})'
        row = dict(gene=gene,grade=grade)
        for key, term in (("broad",base),("specific",base+f" AND ({focus})")):
            row[key+"_query"] = term
            try:
                count,ids = search(source,term)
                row[key] = count
                row[key+"_ids"] = ids
            except (ValueError,KeyError,subprocess.CalledProcessError) as exc:
                row[key] = None
                row[key+"_ids"] = []
                row[key+"_error"] = str(exc)[:250]
        row["priority"] = classify(row["broad"],row["specific"],grade)
        evidence.append(row)
        print(gene,row["broad"],row["specific"],flush=True)
    ids = sorted({i for row in evidence for key in ("specific_ids","broad_ids") for i in row[key]})
    refs = {}
    for start in range(0,len(ids),50):
        refs.update(articles(source,ids[start:start+50]))
    for row in evidence:
        for i in dict.fromkeys(row["specific_ids"]+row["broad_ids"]):
            records.append(dict(gene=row["gene"],matched="specific" if i in row["specific_ids"] else "broad",**refs[i]))
    return evidence,records


def review_rows(evidence,records,review):
    lookup = {}
    if review:
        with review.open(encoding="utf-8-sig") as file:
            for r in csv.DictReader(file):
                key = (r["gene"],r["pmid"])
                if key in lookup or r["scope"] not in ("exclude","focus","related") or not r["reason"].strip():
                    raise ValueError("Invalid or duplicate review")
                lookup[key] = r
    for r in records:
        item = lookup.pop((r["gene"],r["pmid"]),{})
        r.update(scope=item.get("scope","pending"),reason=item.get("reason",""))
    if lookup:
        raise ValueError("Review does not match retrieved records")
    for row in evidence:
        hits = [r for r in records if r["gene"]==row["gene"]]
        for level in ("exclude","related","focus","pending"):
            row[level] = sum(r["scope"]==level for r in hits)
        if None in (row["specific"],row["broad"]) or row["specific"]>row["broad"]:
            row["priority"] = "检索异常，暂缓评价"
        elif row["focus"]:
            row["priority"] = "已有专题研究，复核增量"
        elif len(hits)<row["broad"] or row["pending"]:
            row["priority"] = "待补全文献复核"
        elif row["related"]:
            row["priority"] = "优先复核专题空白" if row["grade"]=="A" else "先复核统计稳定性"
        elif hits:
            row["priority"] = "仅见误命中，扩展检索"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--disease",required=True)
    parser.add_argument("--focus",required=True)
    parser.add_argument("--taxon",type=int,required=True)
    parser.add_argument("--network-limit",type=int,help="Include priority genes first, then grade and FDR (1 to 500)")
    parser.add_argument("--online",action="store_true")
    parser.add_argument("--review",type=Path)
    parser.add_argument("--label",default="Proteomics")
    args = parser.parse_args()
    out = args.out
    tables = out/"tables"
    params = json.loads((out/"analysis_parameters.json").read_text())
    expected = {"hsapiens":9606,"mmusculus":10090,"rnorvegicus":10116}.get(params["organism"])
    if expected and expected!=args.taxon:
        parser.error("Organism and taxon disagree")
    source = Source(out/"evidence_cache",args.online)
    strict = pd.read_csv(tables/"strict_differential_proteins.csv",keep_default_na=False)
    if "grade" not in strict:
        parser.error("Requires graded limma analysis")
    df = strict.sort_values(["grade","fdr_bh"]).copy()
    df["gene"] = df.gene.str.upper()
    df = df[df.gene.str.fullmatch(r"[A-Z0-9][A-Z0-9_.-]*")].drop_duplicates("gene")
    available=len(df)
    if args.network_limit is not None:
        if not 1<=args.network_limit<=500:
            parser.error("Invalid network limit")
        shortlist=pd.read_csv(tables/"candidate_validation_priorities.csv").gene.str.upper()
        df=df.assign(priority=df.gene.isin(shortlist)).sort_values(
            ["priority","grade","fdr_bh","gene"],ascending=[False,True,True,True]).head(args.network_limit)
    genes = df.gene.tolist()
    if len(genes)>500:
        parser.error("STRING GET limited to 500 symbols; select a prespecified smaller contrast")
    edges,rejected = network(source,genes,args.taxon)
    print("STRING",len(genes),len(edges),len(rejected),flush=True)
    pd.DataFrame(edges,columns=["a","b","score","experimental","database","textmining"]).to_csv(tables/"ppi_edges.csv",index=False)
    pd.DataFrame(rejected).to_csv(tables/"ppi_unmatched.csv",index=False)
    short = [] if not genes else pd.read_csv(tables/"candidate_validation_priorities.csv").gene.str.upper().tolist()
    evidence,records = literature(source,[(r.gene,r.grade) for r in df.itertuples() if r.gene in short],args.disease,args.focus)
    review_rows(evidence,records,args.review)
    for row in evidence:
        row["degree_700"] = sum(e["score"]>=.7 and row["gene"] in (e["a"],e["b"]) for e in edges)
    pd.DataFrame(evidence).to_csv(tables/"novelty.csv",index=False)
    pd.DataFrame(records,columns=["gene","matched","pmid","title","journal","year","doi","publication_types","url","scope","reason"]).to_csv(tables/"pubmed.csv",index=False)
    manifest = dict(label=args.label,version=VERSION,taxon=args.taxon,disease=args.disease,focus=args.focus,
                    sources=source.log,excluded_edges=len(rejected),strict_rows=len(strict),network_genes=len(genes),available_symbols=available,limit=args.network_limit)
    (out/"research.json").write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
    from dashboard import render
    render(out,df,edges,evidence,records,params,manifest)


if __name__=="__main__":
    main()
