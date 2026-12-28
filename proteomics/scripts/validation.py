"""Independent cohort intake, non-equivalent contrasts stay descriptive."""
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def matrix_effects(frame):
    if frame.unit.isna().any() or frame.unit.duplicated().any() or not frame.arm.isin([0,1]).all():
        raise ValueError('Require unique independent units and binary arm')
    values=frame.drop(columns=['unit','arm']).astype(float)
    if np.isinf(values).any().any():
        raise ValueError('Infinite input')
    a,b=values[frame.arm==1],values[frame.arm==0]
    if min(len(a),len(b))<3:
        raise ValueError('Fewer than three units per arm')
    keep=(a.count()>=max(3,.7*len(a))) & (b.count()>=max(3,.7*len(b)))
    a,b=a.loc[:,keep],b.loc[:,keep]
    se=np.sqrt(a.var()/a.count()+b.var()/b.count())
    if (se<=0).any() or not len(se):
        raise ValueError('Empty panel or undefined variance')
    p=ttest_ind(a,b,equal_var=False,nan_policy='omit').pvalue
    return pd.DataFrame(dict(gene=a.columns,effect=(a.mean()-b.mean()).values,se=se.values,
                             n_case=a.count().values,n_control=b.count().values,p=p,
                             q=multipletests(p,method='fdr_bh')[1]))


def validate(config,base,params,main,tables):
    if (config['case'],config['control'])!=(params['case_label'],params['control_label']):
        raise ValueError('Discovery direction mismatch')
    if config.get('organism')!=params['organism']:
        raise ValueError('Discovery organism mismatch')
    seen={config['study'].upper(),params['input_sha256']}
    results=[]
    units=set()
    if (tables/'design_input.csv').exists():
        units=set(pd.read_csv(tables/'design_input.csv',dtype=str).sample_id)
    if (tables/'pair_order.csv').exists():
        units.update(pd.read_csv(tables/'pair_order.csv',dtype=str).patient_id)
    discovery=main.loc[main.gene.notna(),['gene','strict','log2FC_case_vs_control']].copy()
    discovery=discovery[~discovery.gene.duplicated(keep=False)]
    for c in config['cohorts']:
        if c.get('organism')!=params['organism']:
            raise ValueError('External organism mismatch')
        path=base/c['file']
        digest=sha(path)
        if c['id'].upper() in seen or digest in seen or not c['basis'].strip():
            raise ValueError('Duplicate dataset or missing provenance')
        seen.update([c['id'].upper(),digest])
        if c['direction'] not in (-1,1) or c['scope'] not in ('matched','context','selected'):
            raise ValueError('Invalid direction or scope')
        if c['independence'] not in ('separate_repository','separate_publication','confirmed_disjoint'):
            raise ValueError('Cohort overlap unresolved')
        data=pd.read_csv(path)
        if c['scope']=='matched' and c['independence']!='confirmed_disjoint':
            raise ValueError('Matched validation requires documented disjoint cohorts')
        if c['type']=='matrix':
            ids=set(data.unit.astype(str))
            if ids & units:
                raise ValueError('Overlapping unit identifiers: verify independence and namespace')
            units.update(ids)
            res=matrix_effects(data)
            if c['direction']==-1:
                res[['n_case','n_control']]=res[['n_control','n_case']].values
        elif c['type']=='summary':
            res=data.copy()
        else:
            raise ValueError('Invalid cohort type')
        if res.gene.isna().any() or res.gene.duplicated().any() or not np.isfinite(res.effect).all():
            raise ValueError('Invalid external gene or effect')
        if res.empty:
            raise ValueError('Empty external cohort')
        res['effect']*=c['direction']
        res['cohort']=c['id']
        res['scope']=c['scope']
        res['unit']=c['unit']
        res['source_sha256']=digest
        res=res.merge(discovery,on='gene',how='left')
        res['agreement']=np.sign(res.effect)*np.sign(res.log2FC_case_vs_control)
        res['eligible']=c['scope']=='matched' and c['independence']=='confirmed_disjoint' and c['unit']=='log2FC'
        results.append(res)
    merged=pd.concat(results,ignore_index=True) if results else pd.DataFrame(columns=['gene','effect','eligible','strict','agreement','cohort'])
    merged.to_csv(tables/'cross_cohort.csv',index=False)
    eligible=merged[merged.eligible.eq(True)&merged.agreement.notna()].copy()
    pooled=[]
    if 'se' in eligible:
        for gene,g in eligible.groupby('gene'):
            g=g[np.isfinite(g.se)&(g.se>0)]
            if len(g)<2:
                continue
            w=1/g.se**2
            eff=np.average(g.effect,weights=w)
            q=(w*(g.effect-eff)**2).sum()
            tau=max(0,(q-len(g)+1)/(w.sum()-(w*w).sum()/w.sum()))
            weights=1/(g.se**2+tau)
            mean=np.average(g.effect,weights=weights)
            half=1.96/np.sqrt(weights.sum())
            pooled.append([gene,len(g),mean,mean-half,mean+half,tau,max(0,(q-len(g)+1)/q) if q else 0])
    pd.DataFrame(pooled,columns=['gene','k','effect','low','high','tau2','I2_fraction']).to_csv(tables/'meta_analysis.csv',index=False)
    return merged


def audit(out,config,base):
    t=out/'tables'
    params=json.loads((out/'analysis_parameters.json').read_text())
    read=lambda n:pd.read_csv(t/(n+'.csv'))
    a=read('all_tested_proteins')
    strict=read('strict_differential_proteins')
    design=read('design_input')
    html=(out/'report.html').read_text()
    q=multipletests(a.p_value,method='fdr_bh')[1]
    fdr=q<params['fdr']
    mask=fdr & a.log2FC_case_vs_control.abs().ge(params['log2fc'])
    checks={}
    checks['unique_protein_rows']=a.id.is_unique
    checks['BH_FDR']=np.allclose(q,a.fdr_bh,atol=1e-12,rtol=1e-7)
    checks['FDR_table']=set(a.id[fdr])==set(read('fdr_significant_proteins').id)
    checks['strict_table']=set(strict.id)==set(a.id[mask]) and len(strict)==mask.sum() and (a.strict==mask).all()
    checks['direction']=all(set(read('strict_'+key).id)==set(a.id[mask & (a.log2FC_case_vs_control*sign>0)]) for key,sign in [('higher',1),('lower',-1)])
    pred=np.select([mask & a.stable & (a.same==a.total)&a.low_tail_same,mask,fdr],['A','B','C'],default='D')
    checks['grades']=(a.grade==pred).all()
    checks['design']=design.sample_id.is_unique and list(read('expression_input').columns[1:])==list(design.sample_id) and len(read('sample_qc'))==len(design)
    checks['model']=params['model']=='limma' and 'limma' in html and len(read('primary_fit'))==len(a)
    checks['report_counts']=(f'<b>{len(strict)}</b><br>严格差异蛋白' in html and f'<td>FDR显著蛋白</td><td>{fdr.sum()}</td>' in html) or (f'<td>Tested proteins</td><td>{len(a)}</td>' in html and f'<td>{len(strict)}</td>' in html)
    for k in ['input','metadata','gmt']:
        if k in config:
            checks[k+'_hash']=sha(base/config[k])==params[k+'_sha256']
    status=read('network_status').iloc[0]
    checks['WGCNA_guard']=status.n==len(design) and (status.status=='skipped' or (len(design)>=20 and (out/'figures/modules.png').exists() and read('membership').id.is_unique))
    lit=read('literature_queries')
    checks['search_recorded']=lit.status.isin(['ok','partial','failed']).all() and not lit.duplicated(['gene','level']).any()
    checks['literature_hash']=all(sha(out/'literature_cache'/r['file'])==r['sha256'] for r in json.loads((out/'literature_sources.json').read_text()))
    if params.get('gmt_sha256'):
        g=read('gsea')
        checks['GSEA']=g.pathway.is_unique and g.padj.dropna().between(0,1).all() and 'fgseaMultilevel' in html
    import re
    checks['config_hash']=json.loads((out/'discovery.json').read_text())['config']==config
    checks['discovery_page']=(out/'discovery.html').is_file() and 'href="discovery.html"' in html
    checks['review_hash']=not config.get('review') or sha(base/config['review'])==json.loads((out/'discovery.json').read_text())['review_hash']
    for name in ['report.html','discovery.html']:
        if (out/name).exists():
            links=re.findall(r"""(?:src|href)=["']([^"']+)""",(out/name).read_text())
            checks['assets_'+name]=all((out/link).is_file() for link in links if link!='tables/audit.csv' and not link.startswith(('http:','https:','#','data:')))
    cross=read('cross_cohort')
    checks['cohort_hash']=all(set(cross.loc[cross.cohort==c['id'],'source_sha256'])=={sha(base/c['file'])} for c in config['cohorts'])
    scores=read('scores')
    checks['score_bounds']=set(scores.id)==set(strict.id) and scores.score.between(0,100).all() and scores.coverage.between(0,1).all()
    checks['validation_sign']=np.allclose(cross.agreement,np.sign(cross.log2FC_case_vs_control)*np.sign(cross.effect),equal_nan=True) if len(cross) else True
    checks['shortlist']=set(lit.gene)==set(read('candidate_validation_priorities').gene) if len(strict) else not len(lit)
    checks['rank_contradictions']=scores.loc[scores.hold,'rank_in_profile'].isna().all()
    checks['literature_ids']=set(read('reviewed_literature').pmid)==set(read('literature_records').pmid)
    checks['output_hashes']=all(sha(out/f)==digest for f,digest in json.loads((out/'discovery.json').read_text())['outputs'].items())
    if config.get('precision'):
        from precision import verify
        checks.update(verify(out,config,base))
    report=pd.DataFrame({'check':list(checks),'passed':list(checks.values())})
    report.to_csv(t/'audit.csv',index=False)
    if not all(checks.values()):
        raise ValueError('Audit failed: '+str([k for k,v in checks.items() if not v]))
    return len(checks)
