"""Integrate validation, robustness, WGCNA and reviewed literature without imputing evidence."""
import argparse
import html
import json
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from validation import audit, validate, sha

DEFAULT={'stat':20,'robust':15,'external':25,'network':15,'literature':15,'feasibility':10}
LEVELS={'protein':1,'model':.5,'transcript':.5,'genetic':.35,'related':.25,'review':.15,
        'contradiction':0,'exclude':np.nan,'pending':np.nan}


def review(tables,config,base):
    refs=pd.read_csv(tables/'literature_records.csv',dtype={'pmid':str})
    queries=pd.read_csv(tables/'literature_queries.csv')
    if config.get('review'):
        rv=pd.read_csv(base/config['review'],dtype={'pmid':str})
        keys=['gene','pmid'] if 'gene' in rv else ['pmid']
        if not rv.level.isin(LEVELS).all() or rv.reason.isna().any():
            raise ValueError('Unknown review level or missing reason')
        refs=refs.rename(columns={'level':'query_level'}).merge(rv,on=keys,how='outer',validate='many_to_one',indicator=True)
        if (refs._merge=='right_only').any():
            raise ValueError('Unmatched review PMID')
        refs=refs.drop(columns='_merge')
    else:
        refs=refs.rename(columns={'level':'query_level'}).assign(level='pending',reason='')
    refs['level']=refs.level.fillna('pending')
    flags=refs.publication_types.fillna('').str.contains('Retracted Publication|Retraction of Publication',case=False)
    refs.loc[flags,'level']='exclude'
    refs.loc[flags,'reason']='撤稿标记，排除'
    refs.to_csv(tables/'reviewed_literature.csv',index=False)
    summary=[]
    for gene,g in queries.groupby('gene'):
        r=refs[refs.gene==gene]
        status='完整检索式' if (g.status=='ok').all() else '部分词项受限'
        if g.status.eq('failed').any():
            status='检索失败'
        if len(r)<g.hits.max() or 'pending' in r.level.values:
            status+=' · 待补复核'
        available=r.level.map(LEVELS)
        if 'contradiction' in r.level.values:
            note='方向矛盾，暂停排序'
        elif '检索失败' in status or '待补' in status:
            note='待完成检索与复核'
        elif 'protein' in r.level.values:
            note='已有可比蛋白证据'
        elif not available.notna().any():
            note='先核查别名和误命中'
        else:
            note='可追查蛋白层增量'
        summary.append([gene,len(r),int(available.notna().sum()),status,note,
                        np.nan if 'contradiction' in r.level.values else available.max()])
    s=pd.DataFrame(summary,columns=['gene','records','relevant','coverage_note','gap','literature'])
    s.to_csv(tables/'literature_summary.csv',index=False)
    trend=refs.groupby(['gene','year','level'],dropna=False).size().rename('records').reset_index()
    trend.to_csv(tables/'literature_by_year.csv',index=False)
    return s,refs


def weighted(frame,weights):
    w=pd.Series(weights,dtype=float)
    if set(w.index)!=set(DEFAULT) or not np.isfinite(w).all() or (w<0).any() or w.sum()<=0:
        raise ValueError('Invalid evidence weights')
    x=frame[w.index]
    if ((x<0)|(x>1)).any().any():
        raise ValueError('Invalid score input')
    denom=x.notna().dot(w)
    return 100*x.mul(w).sum(axis=1)/denom.replace(0,np.nan),denom/w.sum()


def module_terms(t,gmt,main):
    from scipy.stats import hypergeom
    from statsmodels.stats.multitest import multipletests
    u=pd.read_csv(t/'network_universe.csv').merge(main[['id','gene']],how='left')
    index=pd.read_csv(t/'protein_index.csv',low_memory=False)
    if 'Gene' in index:
        u['gene']=u.gene.fillna(u.id.map(index.set_index('id').Gene))
    u=u.dropna(subset=['gene'])
    u['gene']=u.gene.str.upper()
    u=u[~u.gene.duplicated(keep=False)]
    universe=set(u.gene)
    sets=[]
    with gmt.open() as f:
        for line in f:
            name,desc,*symbols=line.strip().split(chr(9))
            hit=set(symbols)&universe
            if 5<=len(hit)<=min(500,len(universe)-1):
                sets.append((name,desc,hit))
    results=[]
    for k,m in u[u.module>0].groupby('module'):
        genes=set(m.gene)
        for name,desc,hit in sets:
            match=sorted(genes & hit)
            results.append([k,name,desc,len(match),len(genes),len(hit),len(universe),';'.join(match)])
    r=pd.DataFrame(results,columns=['module','term','description','hits','size','term_size','universe','genes'])
    if len(r):
        r['p']=hypergeom.sf(r.hits-1,r.universe,r.term_size,r['size'])
        r['q']=multipletests(r.p,method='fdr_bh')[1]
        r=r.sort_values('q')
    r.to_csv(t/'module_terms.csv',index=False)


def score(rows,cross,lit,t,config,base):
    a=rows[rows.strict].copy()
    a['stat']=.5*(-np.log10(a.fdr_bh.clip(lower=1e-10))/10)+.5*(a.log2FC_case_vs_control.abs()/3).clip(upper=1)
    a['robust']=(a.same/a.total+a.stable.astype(float)+a.low_tail_same.astype(float))/3
    eligible=cross[cross.eligible.eq(True)&cross.agreement.notna()]
    a['external']=a.gene.map(eligible.agreement.eq(1).groupby(eligible.gene).mean())
    a['network']=np.nan
    if pd.read_csv(t/'network_status.csv').iloc[0].status=='run':
        membership=pd.read_csv(t/'membership.csv').merge(pd.read_csv(t/'modules.csv'),on='module')
        membership['network_score']=membership.kME.abs().clip(upper=1)*membership.stability
        if config.get('gmt'):
            module_terms(t,base/config['gmt'],rows)
        membership.merge(rows[['id','gene','accession']],on='id',how='left').to_csv(t/'module_proteins.csv',index=False)
        a=a.merge(membership[['id','module','kME','stability','network_score']],how='left',on='id',validate='one_to_one')
        a['network']=a.pop('network_score')
    a=a.merge(lit[['gene','literature','gap']],how='left',on='gene',validate='many_to_one')
    a['feasibility']=np.nan
    if config.get('feasibility'):
        f=pd.read_csv(base/config['feasibility'])
        if f.reason.isna().any():
            raise ValueError('Feasibility needs supporting reasons')
        a['feasibility']=a.gene.map(f.set_index('gene').value)
    weights=config.get('weights',DEFAULT)
    a['score'],a['coverage']=weighted(a,weights)
    a['profile']=a[list(DEFAULT)].notna().apply(lambda r:'+'.join(r.index[r]),axis=1) if len(a) else pd.Series(dtype='str')
    a['discordant_context']=a.gene.isin(cross.loc[cross.agreement.eq(-1),'gene'])
    a['hold']=a.gap.eq('方向矛盾，暂停排序') | a.gene.isin(eligible.loc[eligible.agreement.eq(-1),'gene'])
    a['rank_in_profile']=a.score.where(~a.hold).groupby(a.profile).rank(ascending=False,method='min')
    sims=[weighted(a,{**weights,k:weights[k]*f})[0] for k in DEFAULT for f in (.5,1.5)]
    a['low']=pd.concat(sims,axis=1).min(axis=1)
    a['high']=pd.concat(sims,axis=1).max(axis=1)
    a=a.sort_values(['hold','profile','rank_in_profile'])
    a.to_csv(t/'scores.csv',index=False)
    return a


def plot_external(z,out):
    if z.empty:
        return ''
    d=z.sort_values('gene').head(45).reset_index(drop=True)
    fig,ax=plt.subplots(1,2,figsize=(10,2+.32*len(d)),squeeze=False)
    for a,key,title in zip(ax[0],['log2FC_case_vs_control','effect'],['Discovery  /  log2FC','External  /  source units']):
        for i,r in d.iterrows():
            se=r['standard_error'] if key!='effect' else r.get('se',np.nan)
            a.errorbar(r[key],i,xerr=1.96*se if np.isfinite(se) else None,fmt='o',color='#14796b' if r.agreement==1 else '#b04d29')
        a.set_yticks(range(len(d)),d.gene+' · '+d.cohort if key!='effect' else ['']*len(d))
        a.axvline(0,color='#94a3b8',ls='--')
        a.set_title(title)
        a.grid(axis='y',alpha=.12)
    fig.tight_layout()
    fig.savefig(out/'figures/validation.png',dpi=150)
    plt.close(fig)
    return '<img src="figures/validation.png"><p>绿点同向，棕点不同向。误差线为估计值 ± 1.96 个标准误；没有标准误时仅标点。左右刻度独立，按符号最多展示 45 行。</p>'


def render(out,cfg,main,scores,cross,lit,refs):
    t=out/'tables'
    e=html.escape
    def table(df):
        return '<div class="scroll">'+df.to_html(index=False,na_rep='—',float_format=lambda v:f'{v:.4g}')+'</div>'
    ext=cross[cross.strict.eq(True)].merge(main[['gene','standard_error']],on='gene')
    status=pd.read_csv(t/'network_status.csv').iloc[0]
    network='本次不建网，原因 '+e(str(status.get('reason','')))+'。少于 20 个样本、配对或协变量设计不自动推断独立网络。'
    if status.status=='run':
        m=pd.read_csv(t/'modules.csv')
        network=f"""按总体检出率 ≥85% 及 MAD 纳入 {status.features} 个蛋白；中位数填补仅用于网络。软阈值 {status.power}，回退设置 {status.fallback}。检出 {len(m)} 个模块，{(m.q<.05).sum()} 个与分组相关（BH &lt; 0.05）。固定模块后做 30 次组内 80% 子抽样，重新估计第一主成分，检查成员相关方向与强度，不代表跨队列模块保留。<img src="figures/modules.png">"""+table(m)
        network+='<p><a href="tables/module_proteins.csv">模块成员及稳定性</a></p>'
        if cfg.get('gmt'):
            terms=pd.read_csv(t/'module_terms.csv')
            if len(terms):
                top=terms[terms.q<.05].drop_duplicates('module')
                network+='<p>每个模块最显著的富集条目，背景为入网且唯一映射的蛋白。对全部模块与基因集组合统一进行 BH 校正。</p>'+table(top[['module','description','hits','q']])+'<a href="tables/module_terms.csv">完整模块富集</a>'
    overlap=len(ext)
    concordant=int((ext.agreement==1).sum())
    conflict='、'.join(ext.loc[ext.agreement.eq(-1),'gene'].astype(str)) or '未见'
    warnings=[]
    if status.n<20:
        warnings.append('小样本探索，未确认配对关系时独立样本估计可能受影响。')
    if not (ext.eligible==True).any():
        warnings.append('本次没有同条件且已确认患者独立的外部效应，不合并估计。')
    sources='<p>'+e(' '.join(warnings))+'</p>'+''.join('<p><b>'+e(c['id'])+' · '+e(c['unit'])+'</b> '+e(c['basis'])+'</p>' for c in cfg['cohorts'])
    cols=['gene','grade','score','coverage','low','high','profile','rank_in_profile','gap']
    shortlist=scores[scores.gene.isin(lit.gene)]
    page=f"""<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{e(cfg['title'])} · 研究复核</title><style>body{{margin:auto;padding:4%;max-width:1100px;background:#f4f7f6;color:#173542;font:16px/1.8 system-ui}}header,section{{background:white;padding:22px;margin:16px 0;border-radius:14px}}header{{background:#113842;color:white}}a{{color:#087063}}header a{{color:#a0efda}}img{{display:block;width:100%;margin:16px auto}}.scroll{{overflow:auto;max-height:420px}}table{{width:100%;font-size:14px;border-collapse:collapse;text-align:left}}th,td{{padding:7px;border:1px solid #d5e1df}}th{{position:sticky;top:0;background:#dcedeb}}input{{padding:10px;margin-bottom:12px}}</style>
<header>PROTEOMICS 0.6.0　/　{e(cfg['study'])}<h1>{e(cfg['title'])}</h1>
{status.n} 份样本　·　{len(main)} 个受检蛋白　·　{len(scores)} 个严格差异　·　{(scores.grade=='A').sum()} 个 A 级<br>
<a href="report.html">统计报告</a>　<a href="tables/audit.csv">自动审计</a>　<a href="tables/scores.csv">完整评分</a></header>
<section><h2>01　外部证据</h2>{sources}
严格差异集中有 {overlap} 个蛋白与外部资料形成比较，{concordant} 个同向。符合严格独立且同条件要求的比较共 {int(ext.eligible.sum())} 条。反向条目为 {e(conflict)}。缺测不算反向。
{plot_external(ext,out)}<a href="tables/cross_cohort.csv">全部外部记录</a></section>
<section><h2>02　共表达网络</h2>{network}</section>
<section><h2>03　证据评分</h2>默认从统计强度、内部稳健性、外部验证、网络、文献和可行性六方面评估。实际权重 {e(str(cfg.get('weights',DEFAULT)))}。score 为有证据维度的加权分，coverage 为可用权重占比，low / high 为单项权重上下浮动 50% 的分数范围。stat 为统计证据，robust 为内部稳定性，external 为独立验证，network 为模块成员稳定性，literature 为文献证据，feasibility 为实验可行性。仅比较相同 profile，空白不计零分。分数不是验证成功率。<h3>候选面板</h3>{table(shortlist[cols])}
<details><summary>搜索全部严格差异蛋白</summary><input placeholder="基因符号" oninput="for(let r of this.nextElementSibling.querySelectorAll('tbody tr'))r.hidden=!r.cells[0].textContent.toUpperCase().includes(this.value.toUpperCase())">{table(scores[cols])}</details></section>
<section><h2>04　文献覆盖与研究增量</h2>每个检索式最多读取相关性前 10 条，按基因和 PMID 去重。部分词项受限指检索服务未能匹配部分短语。相关文献包括间接背景，未命中不证明创新性。文献相关性由题名与摘要复核，未做全文系统综述。{table(lit)}
<a href="tables/literature_queries.csv">检索式及告警</a>　<a href="tables/reviewed_literature.csv">复核表</a>　<a href="tables/literature_by_year.csv">已读记录年度分布</a>
<details><summary>逐篇核查</summary>"""
    for r in refs.itertuples():
        page+=f'<p>{e(r.gene)} · {e(r.level)} · <a href="https://pubmed.ncbi.nlm.nih.gov/{int(r.pmid)}/">{e(r.title)}</a><br>{e(str(r.reason))}</p>'
    page+='</details></section></html>'
    (out/'discovery.html').write_text(page)
    file=out/'report.html'
    original=file.read_text()
    if 'href="discovery.html"' not in original:
        file.write_text(original.replace('</h1>','</h1><a href="discovery.html">外部队列、共表达与研究证据 →</a>',1))


def run(out,config,only_audit=False):
    base=config.parent
    cfg=json.loads(config.read_text())
    t=out/'tables'
    params=json.loads((out/'analysis_parameters.json').read_text())
    if not only_audit:
        for key in ['input','metadata','gmt']:
            if key in cfg and sha(base/cfg[key])!=params.get(key+'_sha256'):
                raise ValueError('Source mismatch: '+key)
        subprocess.run(['Rscript','--vanilla',str(Path(__file__).with_name('modules.R')),str(out)],check=True)
        main=pd.read_csv(t/'all_tested_proteins.csv')
        cross=validate(cfg,base,params,main,t)
        lit,refs=review(t,cfg,base)
        scores=score(main,cross,lit,t,cfg,base)
        render(out,cfg,main,scores,cross,lit,refs)
        if cfg.get('precision'):
            from precision import build
            build(out,cfg,base)
        (out/'discovery.json').write_text(json.dumps(dict(config=cfg,config_hash=sha(config),version='0.6.0',
            review_hash=sha(base/cfg['review']) if cfg.get('review') else None,
            outputs={str(f.relative_to(out)):sha(f) for f in out.rglob('*') if f.is_file() and (f.suffix in ('.csv','.png','.html') or f.name=='summary.json') and f.name!='audit.csv'}),ensure_ascii=False,indent=2))
    print(cfg['study'],audit(out,cfg,base),'checks passed')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--only-audit',action='store_true')
    run(**vars(parser.parse_args()))
