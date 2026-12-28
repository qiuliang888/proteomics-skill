"""Expanded PubMed discovery. Co-mentions require review, never score as a finding."""
import argparse
import json
import subprocess
from pathlib import Path

import pandas as pd
from research import Source, NCBI, articles


def collect(out,disease,focus,online=False):
    tables=out/'tables'
    if json.loads((out/'analysis_parameters.json').read_text())['organism']!='hsapiens':
        raise ValueError('Human symbol database only')
    subprocess.run(['Rscript','--vanilla',str(Path(__file__).with_name('literature.R')),str(tables)],check=True)
    src=Source(out/'literature_cache',online)
    aliases=pd.read_csv(tables/'aliases.csv',keep_default_na=False)
    unique=aliases.groupby('ALIAS').SYMBOL.nunique()
    rows=[]
    for gene,g in aliases.groupby('SYMBOL'):
        terms=[gene,*g.GENENAME.unique(),*(x for x in g.ALIAS if len(x)>=4 and unique[x]==1)]
        prefix='('+' OR '.join('"'+x+'"[tiab]' for x in dict.fromkeys(terms) if x)+') AND ('+disease+')'
        for level,q in [('disease',prefix),('focus',prefix+' AND ('+focus+')')]:
            row=dict(gene=gene,level=level,query=q,status='ok',ids='',hits=None)
            try:
                obj=json.loads(src.get(NCBI+'esearch.fcgi',dict(db='pubmed',term=q,retmode='json',
                    retmax=10,sort='relevance',tool='proteomics_skill')))['esearchresult']
                warnings=obj.get('warninglist',{})
                if obj.get('error') or obj.get('errorlist') or warnings.get('phrasesignored'):
                    raise ValueError(str(obj.get('errorlist',warnings)))
                row.update(hits=int(obj['count']),ids=';'.join(obj['idlist']),
                           translation=obj.get('querytranslation',''),warnings=str(warnings))
                if warnings.get('quotedphrasesnotfound'):
                    row['status']='partial'
            except (KeyError,ValueError,subprocess.CalledProcessError) as exc:
                row.update(status='failed',error=str(exc)[:200])
            rows.append(row)
            print(gene,level,row.get('hits'),row['status'],flush=True)
    if not rows:
        rows=pd.DataFrame(columns=['gene','level','query','status','ids','hits'])
    pd.DataFrame(rows).to_csv(tables/'literature_queries.csv',index=False)
    ids=sorted({i for r in rows for i in r['ids'].split(';') if i})
    refs={}
    for start in range(0,len(ids),40):
        refs.update(articles(src,ids[start:start+40]))
    records={}
    for r in rows:
        for pmid in filter(None,r['ids'].split(';')):
            records[r['gene'],pmid]=dict(gene=r['gene'],level=r['level'],**refs[pmid])
    frame=pd.DataFrame(records.values(),columns=['gene','level','pmid','title','journal','year','doi','publication_types','url'])
    frame.to_csv(tables/'literature_records.csv',index=False)
    (out/'literature_sources.json').write_text(json.dumps(src.log,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--disease',required=True)
    p.add_argument('--focus',required=True)
    p.add_argument('--online',action='store_true')
    collect(**vars(p.parse_args()))
