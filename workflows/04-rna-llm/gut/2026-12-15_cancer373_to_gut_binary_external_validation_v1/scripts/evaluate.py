from train import *
from sklearn.metrics import roc_curve, precision_recall_curve
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import brier_score_loss
T=read(R/'thresholds.tsv').set_index('method')
C=read(R/'cancer_oof.tsv')
for f,h in json.loads((B/'summary.json').read_text())['output_checksums'].items():
    if f.endswith('full_data.joblib') or f in ['sample_labels_and_folds.tsv','oof_predictions.tsv']:
        assert sha(B/f)==h
ids,X=data('gut')
g=pd.read_csv(I/'sample-info.txt',encoding='utf-8-sig').set_index('samples')
assert len(ids)==len(g)==401 and set(ids)==set(g.index) and not set(ids)&set(C.sample_id)
assert set(read(I/'gut_exp.tsv').feature)==set(read(I/'cancer373_exp.tsv').feature)
g=g.loc[ids].copy()
assert set(zip(g.group,g.batch))=={('positive','PDAC'),('negative','HD')}
y=g['label']=(g.group=='positive').astype(int).values
assert y.sum()==284
paths={'C0':B/'models/expression_full_data.joblib','C8':B/'models/codonbert_full_data.joblib','C1':M/'C1.joblib'}
for k,path in paths.items():
    m=joblib.load(path)
    g[k]=m.predict_proba(X[k])[:,1]
    assert np.isfinite(g[k]).all()
    for a in ['default','sp90','sp95']:
        g[k+'_'+a]=(g[k]>=T.loc[k,a]).astype(int)
save(g.reset_index(),'gut_predictions')
rng=np.random.default_rng(20261215)
def draws(y):
    return np.vstack([np.arange(len(y)),np.hstack([rng.choice(j,(2000,len(j))) for j in (np.where(y==0)[0],np.where(y==1)[0])])])
def metrics(y,p,idx,k):
    pos=y.sum()
    neg=len(y)-pos
    # Group ties before integrating the PR staircase and trapezoidal ROC.
    u,r=np.unique(-p,return_inverse=True)
    r=r.reshape(-1)
    offsets=np.arange(len(idx))[:,None]*len(u)
    def counts(label):
        a=offsets+r[idx]
        return np.bincount(a[y[idx]==label],minlength=len(idx)*len(u)).reshape(len(idx),-1)
    a,b=counts(1),counts(0)
    tp,fp=a.cumsum(1),b.cumsum(1)
    out=dict(AUROC=((tp-a*.5)*b).sum(1)/(pos*neg),
             AP=(a*tp/np.maximum(1,tp+fp)).sum(1)/pos,
             Brier=((p-y)**2)[idx].mean(1))
    for name in ['default','sp90','sp95']:
        mask=(-u>=T.loc[k,name])
        se=a[:,mask].sum(1)/pos
        sp=1-b[:,mask].sum(1)/neg
        out[name+'_sens']=se
        out[name+'_spec']=sp
        out[name+'_BA']=(se+sp)/2
    for q in [90,95]:
        out['ROC_sens_at_'+str(q)]=np.where(fp*100<=(100-q)*neg,tp,0).max(1)/pos
    np.testing.assert_allclose([out[s][0] for s in ['AUROC','AP','Brier']],[roc_auc_score(y,p),average_precision_score(y,p),brier_score_loss(y,p)])
    return out
def summary(d):
    return [d[0],*np.percentile(d[1:],[2.5,97.5])]
idx=draws(y)
values={k:metrics(y,g[k].values,idx,k) for k in paths}
rows=[]
for k,v in values.items():
    for metric,d in v.items():
        rows.append([k,metric,*summary(d)])
        if k!='C8':
            rows.append(['C8-'+k,metric,*summary(values['C8'][metric]-d)])
save(pd.DataFrame(rows,columns=['method','metric','estimate','low','high']),'gut_metrics')
fig,axes=plt.subplots(1,3,figsize=(13,4.6),layout='constrained')
bins=[]
for k,color in zip(paths,['#254878','#c44c29','#158478']):
    p=g[k].values
    f,t,_=roc_curve(y,p)
    pr,re,_=precision_recall_curve(y,p)
    axes[0].plot(f,t,color=color,label=f'{k}   {roc_auc_score(y,p):.3f}')
    axes[1].step(re,pr,where='post',color=color,label=f'{k}   {average_precision_score(y,p):.3f}')
    dots=[]
    for j in range(10):
        mask=np.minimum((p*10).astype(int),9)==j
        if mask.any():
            dots.append([p[mask].mean(),y[mask].mean()])
            bins.append([k,j/10,(j+1)/10,mask.sum(),*dots[-1]])
    axes[2].plot(*np.array(dots).T,'o-',ms=4,color=color,label=k)
for i,(ax,title,x,l) in enumerate(zip(axes,['ROC  /  AUROC','Precision-recall  /  AP','Calibration'],['False positive rate','Recall','Mean prediction'],['True positive rate','Precision','PDAC proportion'])):
    ax.plot([0,1],[y.mean()]*2 if i==1 else [0,1],'--',color='.6')
    ax.set(title=title,xlabel=x,ylabel=l,xlim=(-.02,1.02),ylim=(-.02,1.02))
    ax.legend(frameon=False,loc='lower right')
    ax.set_box_aspect(1)
fig.suptitle('Gut external validation   |   284 PDAC versus 117 HD')
fig.savefig('figures/gut.pdf')
fig.savefig('figures/gut.png',dpi=180)
save(pd.DataFrame(bins,columns=['method','left','right','n','mean_score','fraction_PDAC']),'calibration')
