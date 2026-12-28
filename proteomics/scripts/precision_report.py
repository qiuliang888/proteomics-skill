"""Integrated Chinese statistical review for the protein workflow."""
import html
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

escape=html.escape


def render_precision(out,info):
    t=out/'precision'
    z=pd.read_csv(t/'evidence.csv')
    s=z[z.strict]
    q=info['alpha']
    h=['<section id="precision060"><h2>统计复核与外部证据 · v0.6.0</h2>']
    h.append(f"""<p>主分析严格差异 {len(s)} 项。经留一、重抽样、两种缺失值处理和本队列可用的校正模型复核后，<b>{int(s.robust.sum())} 项</b>保留。该交集用于筛选，未定义新的联合显著性。外部证据独立呈现。</p>""")
    h.append('<p><a href="precision/robust.csv">稳健候选</a>　<a href="precision/evidence.csv">全部蛋白复核</a>　<a href="precision/summary.json">设计及指纹</a></p>')
    h.append(f"""<h3>缺失值与重抽样</h3><p>在覆盖率过滤前的 {info['missing_family']} 个可审计蛋白中，{info['missing_hits']} 个检出率存在组间差异（{'配对精确检验' if info['paired'] else 'Fisher 双侧精确检验'}，BH q &lt; {q}）。这不能单独确定缺失机制。仅在固定受检集合上用行中位数、逐样本第 1 百分位分别补值并重新拟合。主模型不填补。</p>""")
    h.append(f"""<p>按{'完整患者对' if info['paired'] else '组内样本'}有放回重抽 {info['reps']:,} 次，统计原始对数均值差，未重新估计协变量。严格候选中 {s.bootstrap_supported.sum()} 个满足有效抽样和同向比例均至少 95%、百分位区间不跨零。另要求所有留一方向稳定，以及各可用复核模型都同向且达到主阈值。表中重抽比例是效应达标比例，不是重新检验的显著率。</p>""")
    labels={'median_fill':'中位数','low_fill':'低尾填补','batch_refit':'批次','clinical_reference':'完整病例参照','clinical_effects':'连续校正'}
    h.append('<div style="overflow:auto"><table><thead><tr><th>单项复核</th><th>可检验</th><th>原严格候选仍达标</th></tr></thead><tbody>')
    for name in info['layers']:
        h.append(f'<tr><td>{labels[name]}</td><td>{s[name+"_q"].notna().sum()}</td><td>{s[name+"_kept"].sum()}</td></tr>')
    h.append('</tbody></table></div>')
    if info['n']<15:
        h.append('<p>样本数较小，重抽样的有效信息有限，不能代替独立患者验证。</p>')
    if info.get('multi'):
        a=pd.read_csv(t/'multi_results.csv')
        h.append('<h3>多组比较</h3><p>各组检出率均至少 70%，所有比较与蛋白合并控制 BH FDR。各对比的显著数如下。</p>')
        for contrast,g in a.groupby('contrast'):
            h.append(f'<p>{escape(contrast)}　{g.global_q.lt(q).sum()} / {len(g)}</p>')
    b=info['batch']
    if b and b['levels']>1:
        a=pd.read_csv(t/'batch_pca.csv')
        fig,axes=plt.subplots(1,2,figsize=(9,3.7),layout='constrained')
        for ax,step in zip(axes,['before','after']):
            scores=pd.read_csv(t/('scores_'+step+'.csv'))
            for arm,g in scores.groupby('group'):
                ax.scatter(g.PC1,g.PC2,s=22,alpha=.75,label='Case' if arm else 'Control')
            ax.set(title='Before' if step=='before' else 'Batch removed for display',xlabel='PC1',ylabel='PC2')
            ax.legend(frameon=False)
        fig.savefig(t/'batch.png',dpi=160)
        plt.close(fig)
        h.append(f"""<h3>批次</h3><p>{b['levels']} 个批次中有 {b['shared']} 个同时包含两组，共 {b['overlap']} 例。控制组别后，批次对校正前 PC1 残差的解释比例为 {a.partial_batch_R2.iloc[0]:.1%}。批次数多时拟合比例可能偏高。下图以中位数补值，仅供观察。差异检验直接在模型中加入批次。校正前后的主轴分别估计。</p><img style="max-width:100%" src="precision/batch.png" alt="批次校正前后样本主成分"/>""")
    else:
        h.append('<p>缺少可用的多批次信息，未执行批次校正，无法排除批次影响。</p>')
    if info['clinical']:
        c=info['clinical']
        trend=pd.read_csv(t/'clinical_trends.csv')
        h.append(f"""<h3>临床关联</h3><p>完整病例 {c['n']} 例，排除缺失 {c['excluded']} 例。用相同病例计算参照模型与连续校正模型，{'两者均纳入批次。' if b else '无批次校正。'}协变量系数表示控制其他变量后每增加一个标准差的平均对数丰度变化。所有蛋白和连续变量合并做 BH 校正。</p>""")
        for name,g in trend.groupby('term'):
            h.append(f'<p>{escape(name[4:])}　显著关联 {g.global_q.lt(q).sum()} / {g.global_q.notna().sum()} 项。</p>')
        if c['interaction']:
            a=pd.read_csv(t/'interaction.csv')
            h.append(f"<p>组别与 {escape(c['interaction'])} 交互，{a.q.lt(q).sum()} 项通过 BH 校正。未显著不等于没有交互。</p>")
    else:
        h.append('<p>未提供逐样本临床变量，未做连续关联或交互分析。</p>')
    if 'replication' in info:
        a=pd.read_csv(t/'replication.csv')
        h.append('<h3>独立队列与异质性</h3>')
        for k,g in a[a.primary_strict].groupby('target'):
            h.append(f'<p>{escape(k)}　原严格候选中 {len(g)} 项有唯一标准名，{g.testable.sum()} 项两侧可检验，{g.same_direction.sum()} 项同向，{g.replicated.sum()} 项在外部同向且通过 FDR，其中 {g.strict_replication.sum()} 项也通过效应阈值。</p>')
        m=pd.read_csv(t/'pooled_effects.csv')
        h.append(f'<p>对 {len(m)} 个共同符号按标准误做 DerSimonian–Laird 随机效应合并，其中 {m.I2_pct.gt(75).sum()} 个 I² 超过 75%。跨平台动态范围、病例构成与少量研究均会影响估计，合并区间仅作探索。供者编号和研究来源核对不能代替遗传身份鉴定。</p>')
    else:
        h.append('<p>缺少可等价合并的独立全量队列。不同终点、部分抗体或仅发表的筛选表仅供参考。</p>')
    cols=['gene','accession','log2FC_case_vs_control','fdr_bh','boot_low','boot_high','boot_effect_retention','robust']
    h.append('<details><summary>展开严格候选复核明细</summary><div style="max-height:440px;overflow:auto">'+s[cols].sort_values(['robust','fdr_bh'],ascending=[False,True]).to_html(index=False,float_format=lambda v:f'{v:.4g}')+'</div></details>')
    h.append('<details><summary>统计复核表下载</summary><p>'+ '　'.join(f'<a href="precision/{p.name}">{p.stem}</a>' for p in sorted(t.glob('*.csv')) )+'</p></details></section><!-- end060 -->')
    path=out/'report.html'
    text=path.read_text()
    if '<section id="precision060">' in text:
        text=text.split('<section id="precision060">')[0]+text.split('<!-- end060 -->',1)[1]
    link='<a href="#precision060">查看统计复核</a>'
    text=text.replace(link,'')
    start=text.find("<section class='reader-overview'>")
    end=text.find('</section>',start) if start>=0 else -1
    if end>=0:
        i=end+len('</section>')
        text=text[:i]+''.join(h)+text[i:]
    else:
        link=''.join(h)
    path.write_text(text.replace('</h1>','</h1>'+link,1))
