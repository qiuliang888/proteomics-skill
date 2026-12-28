"""Build a local HTML explorer. Inline all data needed for interaction."""
import json
from pathlib import Path

import numpy as np
import pandas as pd


def layout(nodes,edges):
    n = len(nodes)
    if n==0:
        return []
    indices = {g:i for i,g in enumerate(nodes)}
    adjacency = np.zeros((n,n))
    for e in edges:
        i,j = indices[e["a"]],indices[e["b"]]
        adjacency[i,j] = adjacency[j,i] = e["score"]**4
    points = np.random.default_rng(40).normal(size=(n,2))
    for step in range(160):
        delta = points[:,None,:]-points[None,:,:]
        d2 = (delta**2).sum(axis=2)+.001
        force = np.einsum("ij,ijk->ik",.012/d2-adjacency,delta)-.14*points
        points += force/np.maximum(1,np.linalg.norm(force,axis=1,keepdims=True))*.15*(1-step/160)
    points -= points.min(axis=0)
    points = points/np.maximum(.01,points.max(axis=0))*[820,485]+[40,30]
    # Snap to nearest available staggered position so every node is clickable.
    grid = np.array([(36+29*i+14*(j%2),32+26*j) for j in range(20) for i in range(29)])
    for k in np.argsort(-adjacency.sum(axis=1)):
        idx = ((grid-points[k])**2).sum(axis=1).argmin()
        points[k] = grid[idx]
        grid = np.delete(grid,idx,axis=0)
    return points.tolist()


def render(out,df,edges,evidence,records,params,manifest):
    genes = df.gene.tolist()
    nodes = []
    for row,xy in zip(df.itertuples(),layout(genes,edges)):
        degree = sum(row.gene in (e["a"],e["b"]) and e["score"]>=.7 for e in edges)
        nodes.append(dict(gene=row.gene,grade=row.grade,fc=row.log2FC_case_vs_control,
                          q=row.fdr_bh,degree=degree,x=xy[0],y=xy[1]))
    pd.DataFrame(nodes,columns=["gene","grade","fc","q","degree","x","y"]).to_csv(out/"tables/ppi_nodes.csv",index=False)
    data = dict(nodes=nodes,edges=edges,ev=evidence,refs=records,params=params,meta=manifest)
    raw = json.dumps(data,ensure_ascii=False,allow_nan=False).replace("<","\\u003c")
    template = Path(__file__).with_name("research.html").read_text()
    (out/"research.html").write_text(template.replace("__DATA__",raw),encoding="utf8")
    report = out/"report.html"
    if report.exists():
        old = report.read_text()
        if 'href="research.html"' not in old:
            report.write_text(old.replace("</h1>",'</h1><p><a href="research.html">打开交互研究报告 · 互作网络、文献与创新性复核 →</a></p>',1))
