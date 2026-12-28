"""One independent cohort contributes one effect per unambiguous, testable symbol."""
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2,norm
from statsmodels.stats.multitest import multipletests
from validation import sha


def guard(valid,message):
    if not valid:
        raise ValueError(message)


def random_effects(effects,se):
    """DerSimonian-Laird random effects for rows sharing the same set of cohorts."""
    y=np.asarray(effects,float)
    sd=np.asarray(se,float)
    guard(y.shape==sd.shape and y.ndim==2 and y.shape[1]>=2 and (sd>0).all() and
          np.isfinite(y).all() and np.isfinite(sd).all(),'Invalid pooling input')
    w=1/sd**2
    total=w.sum(1)
    mu=(w*y).sum(1)/total
    Q=(w*(y-mu[:,None])**2).sum(1)
    k=y.shape[1]
    c=total-(w*w).sum(1)/total
    tau=np.maximum(0,(Q-k+1)/c)
    I2=100*np.maximum(0,1-(k-1)/np.maximum(Q,1.e-30))
    rw=1/(sd**2+tau[:,None])
    eff=(rw*y).sum(1)/rw.sum(1)
    err=1/np.sqrt(rw.sum(1))
    return pd.DataFrame(dict(k=k,effect=eff,se=err,low=eff-1.96*err,high=eff+1.96*err,
        p=2*norm.sf(abs(eff/err)),Q=Q,Q_p=chi2.sf(Q,k-1),I2_pct=I2,tau2=tau))


def canonical(h):
    a,b=defaultdict(set),defaultdict(set)
    for r in h[h.status.eq('Approved')].fillna('').itertuples():
        a[r.symbol.upper()].add(r.symbol)
        for k in r.prev_symbol.split('|'):
            if k:
                b[k.upper()].add(r.symbol)
    def resolve(v):
        s=str(v).strip().upper()
        z=a[s] or b[s]
        return next(iter(z)) if len(z)==1 else ''
    return resolve


def replicate(out,cfg,base,info):
    opt=cfg['precision']
    if not opt.get('replication'):
        return
    def remember(path):
        info['inputs'][str(path)]=sha(base/path)
        return base/path
    guard(cfg['organism']=='hsapiens' and opt.get('context'),'Human HGNC context required')
    lookup=canonical(pd.read_csv(remember(Path(opt['hgnc'])),sep='\t',dtype=str,keep_default_na=False))
    seen=set()
    units=set()
    allrows=[]
    maps=[]
    results=[]
    detail=[]
    ref=(cfg['case'],cfg['control'])
    for i,spec in enumerate([dict(path=out.resolve(),study=cfg['study'],platform=opt['platform']),*opt['replication']]):
        loc=Path(spec['path'])
        def f(k):
            return remember(loc/k) if i else loc/k
        params=json.loads(f('analysis_parameters.json').read_text())
        raw=f('tables/all_tested_proteins.csv')
        subjects=f('tables/joint_samples.csv')
        guard(params.get('joint_samples_sha256')==sha(subjects),'Stale sample contract')
        ids=pd.read_csv(subjects,dtype=str)
        guard('donor_id' in ids and ids.donor_id.notna().all(),'Donors required for external replication')
        keys=set(ids.donor_id.str.strip().str.upper())
        guard('' not in keys and not keys&units and len(keys)==len(ids),'Repeated or overlapping donor identifiers')
        units.update(keys)
        fingerprint={spec['study'].upper(),sha(raw),params['input_sha256']}
        guard(not seen&fingerprint,'Repeated cohort, input or result')
        seen.update(fingerprint)
        contrast=(params['case_label'],params['control_label'])
        guard(params['organism']==cfg['organism'] and contrast in [ref,ref[::-1]],'Different species or contrast')
        if i:
            guard(spec.get('context')==opt['context'] and spec.get('basis','').strip() and
                  spec.get('source','').startswith('https://'),'Missing external evidence')
        sign=1 if contrast==ref else -1
        a=pd.read_csv(raw)[['gene','accession','log2FC_case_vs_control','standard_error','fdr_bh','strict']].copy()
        a.columns=['original','accession','effect','se','q','primary_strict']
        a['gene']=a.original.fillna('').map(lookup)
        a['effect']*=sign
        a['study']=spec['study']
        a['platform']=spec['platform']
        a['reason']=np.select([a.gene.eq(''),a.gene.duplicated(False),
            ~(a.se.gt(0)&np.isfinite(a.se)&np.isfinite(a.effect)&a.q.between(0,1))],
            ['unmapped','duplicate','invalid'],default='included')
        maps.append(a.copy())
        a=a[a.reason.eq('included')].copy()
        allrows.append(a)
        detail.append(dict(study=spec['study'],n=len(ids),unique=len(a),platform=spec['platform'],multiplier=sign,
                           source=spec.get('source','primary'),basis=spec.get('basis','primary')))
        if i==0:
            primary=a.set_index('gene')
        else:
            z=primary.join(a.set_index('gene'),rsuffix='_external',how='left',validate='1:1')
            z['target']=spec['study']
            z['testable']=z.effect_external.notna()
            z['same_direction']=z.effect*z.effect_external>0
            z['replicated']=z.same_direction & (z.q_external<info['alpha'])
            z['strict_replication']=z.replicated & (abs(z.effect_external)>=info['cut'])
            results.append(z.reset_index())
    t=out/'precision'
    pd.concat(maps).to_csv(t/'replication_mapping.csv',index=False)
    comparisons=pd.concat(results,ignore_index=True)
    comparisons.to_csv(t/'replication.csv',index=False)
    v=pd.concat(allrows,ignore_index=True)
    y=v.pivot(index='gene',columns='study',values='effect')
    se=v.pivot(index='gene',columns='study',values='se')
    y=y.loc[y.index.isin(primary.index)&(y.notna().sum(1)>=2)]
    guard(len(y)>0,'No unique shared genes')
    pieces=[]
    for _,g in y.groupby(list(y.notna().T.to_numpy())):
        b=g.dropna(axis=1)
        r=random_effects(b.values,se.loc[b.index,b.columns].values)
        r.insert(0,'gene',b.index)
        pieces.append(r)
    pooled=pd.concat(pieces,ignore_index=True)
    pooled['q']=multipletests(pooled.p,method='fdr_bh')[1]
    pooled.to_csv(t/'pooled_effects.csv',index=False)
    info['replication']=detail
