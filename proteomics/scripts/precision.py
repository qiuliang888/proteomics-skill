"""Optional v0.6.0 sensitivity layer. Never overwrite primary fit or joint inputs."""
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact,binomtest
from statsmodels.stats.multitest import multipletests
from validation import sha


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def design_check(meta):
    require(meta.sample_id.is_unique and meta.sample_id.notna().all(),'Duplicate or missing samples')
    require(meta.group.notna().all() and meta.groupby('group').size().min()>=3,'Need three samples per arm')


def miss_table(x,case,paired):
    a,b=np.isnan(x[:,case]),np.isnan(x[:,~case])
    if paired:
        require(a.shape==b.shape,'Incomplete sample pairs')
        k=(a&~b).sum(1)
        n=(a!=b).sum(1)
        pv=[binomtest(i,j).pvalue if j else 1. for i,j in zip(k,n)]
    else:
        cache={}
        pv=[]
        for i,j in zip(a.sum(1),b.sum(1)):
            if (i,j) not in cache:
                cache[i,j]=fisher_exact([[i,a.shape[1]-i],[j,b.shape[1]-j]]).pvalue
            pv.append(cache[i,j])
    return pd.DataFrame(dict(missing_case=a.mean(1),missing_control=b.mean(1),
        missing_gap=a.mean(1)-b.mean(1),missing_p=pv,missing_q=multipletests(pv,method='fdr_bh')[1]))


def bootstrap(x,case,paired,reps,seed,cut,baseline):
    """Within-arm resampling of biological units, with whole-pair resampling if paired."""
    require(200<=reps<=10000,'Choose 200 to 10000 resamples')
    rng=np.random.default_rng(seed)
    left,right=x[:,case],x[:,~case]
    if paired:
        require(left.shape==right.shape,'Unmatched pairs')
        left=left-right
    def weights(n):
        return rng.multinomial(n,np.ones(n)/n,size=reps).T.astype(float)
    wa=weights(left.shape[1])
    wb=None if paired else weights(right.shape[1])
    def mean(a,w):
        with np.errstate(invalid='ignore',divide='ignore'):
            return (np.nan_to_num(a)@w)/(np.isfinite(a).astype(float)@w)
    blocks=[]
    for start in range(0,len(x),256):
        sl=slice(start,start+256)
        values=mean(left[sl],wa)
        if not paired:
            values-=mean(right[sl],wb)
        ok=np.isfinite(values)
        n=ok.sum(axis=1)
        ci=np.nanpercentile(values,[2.5,97.5],axis=1)
        direction=(values*baseline[sl,None]>0)
        blocks.append(pd.DataFrame(dict(boot_valid=n,boot_low=ci[0],boot_high=ci[1],
            boot_agreement=direction.sum(1)/np.maximum(n,1),
            boot_effect_retention=(direction&(abs(values)>=cut)).sum(1)/np.maximum(n,1))))
    return pd.concat(blocks,ignore_index=True)


def multi(work,spec,load):
    """A separate, prespecified family of group contrasts on a verified abundance matrix."""
    d=pd.read_csv(load(spec['samples']),dtype=str)
    design_check(d)
    ref=spec['reference']
    require(ref in set(d.group) and d.group.nunique()>=2,'Invalid reference')
    d=d.sort_values('group',key=lambda col:col.ne(ref),kind='stable')
    md=d[['sample_id','group']].copy()
    if spec.get('subject'):
        sub=d[spec['subject']]
        require(sub.notna().all() and sub.nunique()>=4 and sub.duplicated().any(),'Invalid block')
        require(not d.duplicated([spec['subject'],'group']).any(),'Resolve technical replicates')
        md['block']=sub
    elif 'patient_id' in d:
        require(d.patient_id.is_unique,'Repeated observations need a subject block')
    for k in spec.get('continuous',[]):
        md['adjust_'+k]=pd.to_numeric(d[k],errors='raise')
    require(not md.isna().any().any(),'Incomplete multigroup design')
    x=pd.read_csv(load(spec['matrix']),index_col=0)
    require(x.index.is_unique and set(x.columns)==set(d.sample_id),'Multigroup expression mismatch')
    x=x[d.sample_id].apply(pd.to_numeric,errors='raise')
    require(not np.isinf(x.values).any(),'Infinite expression')
    keep=x.std(axis=1)>0
    for _,g in d.groupby('group'):
        keep &= x[g.sample_id].count(axis=1)>=np.ceil(.7*len(g))
    require(keep.sum()>=2,'No multi-group coverage')
    x[keep].to_csv(work/'multi_matrix.csv')
    md.to_csv(work/'multi_design.csv',index=False)
    subprocess.run(['Rscript','--vanilla',str(Path(__file__).with_suffix('.R').resolve()),str(work.resolve()),'multi'],check=True)
    return dict(groups=d.group.value_counts().to_dict(),n=int(keep.sum()),reference=ref,
                subject=spec.get('subject'),scale='log2')


def analyze(out,config,base):
    opt=config['precision']
    t=out/'tables'
    target=out/'precision'
    target.mkdir(exist_ok=True)
    params=json.loads((out/'analysis_parameters.json').read_text())
    require(params['model']=='limma','Run primary limma first')
    if opt.get('batch') or opt.get('continuous'):
        require(not params['factor'] and not params['numeric'],'Start batch/clinical comparisons from an unadjusted limma fit')
    inputs={}
    def load(name):
        f=base/name
        inputs[str(name)]=sha(f)
        return f
    p=pd.read_csv(t/'all_tested_proteins.csv',dtype={'id':str})
    d=pd.read_csv(t/'design_input.csv',dtype={'sample_id':str})
    design=d[['sample_id','arm']].copy()
    meta=pd.read_csv(t/'joint_samples.csv',dtype=str)
    design_check(meta)
    require(sha(t/'joint_samples.csv')==params['joint_samples_sha256'],'Changed sample contract')
    meta=meta.set_index('sample_id').loc[d.sample_id].reset_index()
    case=d.arm.eq(1).values
    paired=params['paired']
    require(np.array_equal(meta.group.eq(config['case']).values,case),'Arm mismatch')
    if paired:
        require(np.array_equal(meta.patient_id[case].values,meta.patient_id[~case].values),'Bad pair order')
    allx=pd.read_csv(t/'expression_input.csv',dtype={'id':str}).set_index('id')
    require(list(allx.columns)==list(d.sample_id) and allx.index.is_unique,'Matrix mismatch')
    x=allx.loc[p.id].copy()
    stats=miss_table(allx.values,case,paired)
    stats.insert(0,'id',allx.index)
    stats['tested']=stats.id.isin(p.id)
    stats.to_csv(target/'missing_patterns.csv',index=False)
    z=p[['id','accession','gene','strict','grade','log2FC_case_vs_control','fdr_bh','same','valid','total']].merge(
        stats,on='id',validate='1:1')
    effect=z.log2FC_case_vs_control.values
    alpha,cut=params['fdr'],params['log2fc']
    reps=int(opt.get('bootstrap',1000))
    seed=int(opt.get('seed',602))
    z=pd.concat([z,bootstrap(x.values,case,paired,reps,seed,cut,effect)],axis=1)
    info=dict(version='0.6.0',n=len(d),tested=len(p),missing_family=len(stats),
              missing_hits=int((stats.missing_q<alpha).sum()),reps=reps,seed=seed,
              paired=paired,alpha=alpha,cut=cut,batch=None,clinical=None)
    if opt.get('clinical_file'):
        key=opt['join_key']
        c=pd.read_csv(load(opt['clinical_file']),dtype={key:str})
        require(c[key].is_unique and set(c[key])==set(meta[key]),'Clinical identifier mismatch')
        meta=meta.merge(c,on=key,validate='1:1')
    batch=opt.get('batch')
    if batch:
        require(meta[batch].notna().all(),'Missing batch')
        cross=pd.crosstab(meta[batch],meta.group)
        cross.to_csv(target/'batch_overlap.csv')
        both=cross.gt(0).all(axis=1)
        require(both.any(),'Batch fully confounded')
        info['batch']=dict(levels=len(cross),shared=int(both.sum()),overlap=int(cross[both].sum().sum()))
        design['batch']=meta[batch]
    cols=opt.get('continuous',[])
    inter=opt.get('interaction')
    require(not inter or inter in cols,'Interaction requires a continuous main effect')
    require(not paired or not (batch or cols),'Use a repeated design for paired covariates')
    if cols:
        for name in cols:
            design['cov_'+name]=pd.to_numeric(meta[name],errors='raise')
        complete=design.notna().all(axis=1)
        info['clinical']=dict(columns=cols,interaction=inter,n=int(complete.sum()),excluded=int((~complete).sum()))
        pd.DataFrame(dict(sample_id=d.sample_id,included=complete,missing=meta[cols].isna().apply(
            lambda row:'|'.join(row.index[row]),axis=1))).to_csv(target/'clinical_coverage.csv',index=False)
    with tempfile.TemporaryDirectory() as temp:
        work=Path(temp)
        x.to_csv(work/'input.csv')
        design.to_csv(work/'design.csv',index=False)
        (work/'upstream.csv').write_bytes((t/'model_design.csv').read_bytes())
        subprocess.run(['Rscript','--vanilla',str(Path(__file__).with_suffix('.R').resolve()),
            str(work),'primary','paired' if paired else 'independent','cov_'+inter if inter else 'none'],check=True)
        if opt.get('multi'):
            info['multi']=multi(work,opt['multi'],load)
        import shutil
        for f in work.iterdir():
            if f.name not in ['input.csv','upstream.csv','multi_matrix.csv','design.csv']:
                shutil.copy2(f,target/f.name)
    if cols:
        a=pd.read_csv(target/'clinical_effects.csv')
        trend=a.loc[a.term.ne('arm')].copy()
        trend['global_q']=np.nan
        valid=trend.p.notna()
        if valid.any():
            trend.loc[valid,'global_q']=multipletests(trend.loc[valid,'p'],method='fdr_bh')[1]
        trend.merge(p[['id','gene','accession']].astype({'id':int}),on='id').to_csv(target/'clinical_trends.csv',index=False)
    layers=['median_fill','low_fill']
    if batch and info['batch']['levels']>1:
        layers.append('batch_refit')
    if cols:
        layers+=['clinical_reference','clinical_effects']
    for name in layers:
        tab=pd.read_csv(target/(name+'.csv'),dtype={'id':str})
        if name=='clinical_effects':
            tab=tab[tab.term.eq('arm')]
        require(tab.id.is_unique and set(tab.id)==set(p.id),'Incomplete refit')
        z=z.join(tab.set_index('id')[['effect','q']].add_prefix(name+'_'),on='id')
        b=z[name+'_effect']
        z[name+'_kept']=(b*effect>0)&(b.abs()>=cut)&(z[name+'_q']<alpha)
    z['bootstrap_supported']=(z.boot_valid>=reps*.95)&(z.boot_agreement>=.95)&(z.boot_low*z.boot_high>0)
    z['robust']=z.strict&z.bootstrap_supported&z['same'].eq(z.total)&z.valid.eq(z.total)
    for layer in layers:
        z['robust'] &= z[layer+'_kept']
    z.to_csv(target/'evidence.csv',index=False)
    z[z.robust].to_csv(target/'robust.csv',index=False)
    info['robust']=int(z.robust.sum())
    info['layers']=layers
    info['inputs']=inputs
    (target/'summary.json').write_text(json.dumps(info,indent=2,ensure_ascii=False))
    return info


def build(out,cfg,base):
    """Run optional precision modules and inject a single versioned section."""
    from replication import replicate
    from precision_report import render_precision
    t=out/'precision'
    if t.exists() and any(t.iterdir()):
        require((t/'summary.json').exists(),'Use a fresh output for an interrupted precision analysis')
        old=json.loads((t/'summary.json').read_text())
        require(old.get('options',cfg['precision'])==cfg['precision'],'Use a fresh output if precision options change')
    info=analyze(out,cfg,base)
    info['options']=cfg['precision']
    replicate(out,cfg,base,info)
    info['source']={k:sha(Path(__file__).with_name(k)) for k in
                    ['precision.py','precision.R','replication.py','precision_report.py']}
    (t/'summary.json').write_text(json.dumps(info,ensure_ascii=False,indent=2))
    render_precision(out,info)


def verify(out,cfg,base):
    t=out/'precision'
    summary=json.loads((t/'summary.json').read_text())
    z=pd.read_csv(t/'evidence.csv')
    primary=pd.read_csv(out/'tables/all_tested_proteins.csv')
    checks={}
    checks['precision_inputs']=all(sha(base/f)==v for f,v in summary['inputs'].items())
    checks['precision_contract']=summary['options']==cfg['precision'] and z.id.is_unique and set(z.id)==set(primary.id)
    keep=z.strict & z.valid.eq(z.total) & z.same.eq(z.total) & z.bootstrap_supported
    for name in summary['layers']:
        x=z[name+'_effect']
        ok=(z[name+'_q']<summary['alpha'])&(x.abs()>=summary['cut'])&(x*z.log2FC_case_vs_control>0)
        require(ok.equals(z[name+'_kept']),'Refit decisions differ')
        keep &= ok
    checks['robust_selection']=keep.equals(z.robust) and set(z.id[keep])==set(pd.read_csv(t/'robust.csv').id)
    checks['bootstrap_bounds']=z.boot_agreement.between(0,1).all() and z.boot_effect_retention.between(0,1).all() and z.boot_valid.between(0,summary['reps']).all()
    m=pd.read_csv(t/'missing_patterns.csv')
    checks['missing_BH']=np.allclose(m.missing_q,multipletests(m.missing_p,method='fdr_bh')[1])
    if 'multi' in summary:
        a=pd.read_csv(t/'multi_results.csv')
        checks['multi_design']=len(a)==summary['multi']['n']*(len(summary['multi']['groups'])-1) and not a.duplicated(['id','contrast']).any()
    if summary['clinical']:
        u=pd.read_csv(t/'clinical_coverage.csv')
        checks['complete_cases']=u.included.sum()==summary['clinical']['n'] and len(u)==summary['n']
    if 'replication' in summary:
        m=pd.read_csv(t/'pooled_effects.csv')
        v=pd.read_csv(t/'replication.csv')
        checks['pooling']=m.gene.is_unique and (m.k>=2).all() and m.I2_pct.between(0,100).all() and np.allclose(m.q,multipletests(m.p,method='fdr_bh')[1])
        checks['replication_direction']=v.same_direction.eq(v.effect*v.effect_external>0).all()
    checks['precision_report']='id="precision060"' in (out/'report.html').read_text()
    return checks
