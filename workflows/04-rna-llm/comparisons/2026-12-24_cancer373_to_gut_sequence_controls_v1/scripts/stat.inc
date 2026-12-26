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
