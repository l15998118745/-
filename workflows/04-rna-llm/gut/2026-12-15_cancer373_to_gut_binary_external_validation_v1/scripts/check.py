from train import *
from sklearn.metrics import confusion_matrix, roc_curve
from scipy.stats import binomtest
g=read(R/'gut_predictions.tsv')
t=read(R/'thresholds.tsv').set_index('method')
c=read(R/'cancer_oof.tsv')
a=read(R/'gut_metrics.tsv').set_index(['method','metric'])
rows=[]
for k in t.index:
    y=g.label.values
    fpr,tpr,_=roc_curve(y,g[k],drop_intermediate=False)
    for q in [90,95]:
        np.testing.assert_allclose(a.loc[(k,'ROC_sens_at_'+str(q)),'estimate'],tpr[fpr<=(100-q)/100].max())
    for op in ['default','sp90','sp95']:
        tn,fp,fn,tp=confusion_matrix(y,g[k]>=t.loc[k,op]).ravel()
        se,sp=tp/(tp+fn),tn/(tn+fp)
        np.testing.assert_allclose([a.loc[(k,op+'_'+m),'estimate'] for m in ['sens','spec','BA']],[se,sp,(se+sp)/2])
        def wilson(n,total):
            return tuple(binomtest(n,total).proportion_ci(method='wilson'))
        rows.append([k,op,t.loc[k,op],(c.loc[c.label==0,k]<t.loc[k,op]).mean(),tn,fp,fn,tp,se,*wilson(tp,tp+fn),sp,*wilson(tn,tn+fp)])
save(pd.DataFrame(rows,columns='method op cutoff OOF_spec tn fp fn tp sens sens_low sens_high spec spec_low spec_high'.split()),'operating_points')
files=[*I.glob('*.tsv'),I/'sample-info.txt',B/'summary.json',B/'sample_labels_and_folds.tsv',B/'oof_predictions.tsv',*B.glob('models/*full_data.joblib'),I/'C1/LogisticRegression.tsv',E/'summary.json',E/'gene_index.tsv',E/'gene_ids.txt',E/'gene_embeddings.npy']
for cohort in ['cancer373','gut']:
    files.extend(E/cohort/f for f in ['sample_ids.txt','expression_aligned.npy','sample_vectors.npy'])
pd.DataFrame([(str(p),p.resolve(),sha(p)) for p in files],columns=['input','path','sha256']).to_csv('provenance/inputs.tsv',sep='\t',index=False)
print('Gut metrics verified')
if '--centers' in sys.argv:
    z=read(R/'center_predictions.tsv')
    rng=np.random.default_rng(20261215)
    assert len(z)==1119 and set(z.method)==set(t.index)
    rows=[]
    for source,sub in c.groupby('source'):
        y=sub.label.values
        pos=y.sum()
        neg=len(y)-pos
        if pos and neg:
            ip,inn=[rng.choice(np.where(y==b)[0],(2000,(y==b).sum())) for b in [1,0]]
        for k in t.index:
            d=z[(z.source==source)&(z.method==k)]
            assert d.sample_id.tolist()==sub.sample_id.tolist() and d.label.tolist()==y.tolist()
            model=joblib.load(M/f'{source}_{k}.joblib')
            assert model['scale'].n_samples_seen_==373-len(y)
            p=d.score.values
            auc=lo=hi=np.nan
            if pos and neg:
                auc=roc_auc_score(y,p)
                # Pairwise rank probability, with half credit for ties.
                ref=np.sort(p[inn],axis=1)
                sims=[(np.searchsorted(v,u,'left')+np.searchsorted(v,u,'right')).mean()/(2*neg) for u,v in zip(p[ip],ref)]
                lo,hi=np.percentile(sims,[2.5,97.5])
            rows.append([source,k,pos,neg,auc,lo,hi,(p[y==1]>=.5).mean() if pos else np.nan,(p[y==0]<.5).mean() if neg else np.nan])
    save(pd.DataFrame(rows,columns='source method cancer healthy AUROC low high sensitivity specificity'.split()),'centers')
    print('All centers verified')
