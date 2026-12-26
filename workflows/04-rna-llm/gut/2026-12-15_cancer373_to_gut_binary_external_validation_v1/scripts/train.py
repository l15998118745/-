from pathlib import Path
import numpy as np, pandas as pd, joblib, hashlib, json, sys, sklearn
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.base import clone
from sklearn.metrics import roc_auc_score, average_precision_score
I=Path('inputs')
E=I/'expression_weighted_samples'
B=I/'binary_L2'
R=Path('results')
M=R/'models'
M.mkdir(exist_ok=True)
def save(df,name):
    df.to_csv(R/(name+'.tsv'),sep='\t',index=False)
def read(p):
    return pd.read_csv(p,sep='\t',float_precision='round_trip')
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def data(c):
    d=E/c
    ids=(d/'sample_ids.txt').read_text().splitlines()
    genes=(E/'gene_ids.txt').read_text().splitlines()
    assert len(set(genes))==len(genes)==5301 and len(set(ids))==len(ids)
    assert read(E/'gene_index.tsv').gene_id.tolist()==genes
    raw=read(I/(c+'_exp.tsv')).set_index('feature')
    assert raw.index.is_unique and len(raw)==5312 and raw.columns.tolist()==ids
    assert np.isfinite(raw.values).all() and raw.min().min()>=0
    print(c,len(ids),raw.sum().describe())
    x=np.load(d/'expression_aligned.npy').T.copy()
    np.testing.assert_allclose(raw.loc[genes].values.T,x,rtol=1e-6)
    w=x/x.sum(1,keepdims=True)
    v=np.load(d/'sample_vectors.npy')
    np.testing.assert_allclose(w@np.load(E/'gene_embeddings.npy').astype(float),v,rtol=1e-6,atol=1e-7)
    for p in [E/'gene_embeddings.npy',E/'gene_ids.txt',d/'sample_ids.txt',d/'expression_aligned.npy',d/'sample_vectors.npy']:
        assert sha(p)==json.loads((E/'summary.json').read_text())['output_checksums'][str(p.relative_to(E))]
    return ids,dict(C0=x,C8=v,C1=w)
def train():
    print(sys.version,sklearn.__version__,np.__version__,pd.__version__)
    ids,X=data('cancer373')
    t=read(B/'sample_labels_and_folds.tsv')
    meta=read(I/'metadata_long.tsv').set_index('sample_id').loc[ids]
    assert t.sample_id.tolist()==ids and t.subtype.tolist()==meta.disease.tolist()
    t['source']=meta.source.values
    y=t.label.values
    assert np.array_equal(y,meta.disease.values!='NC') and y.sum()==275 and len(y)==373
    oo=read(B/'oof_predictions.tsv')
    models={k:joblib.load(B/'models'/(s+'_full_data.joblib')) for k,s in [('C0','expression'),('C8','codonbert')]}
    def fit(k,tr,groups):
        cv=list(StratifiedKFold(3,shuffle=True,random_state=20261403).split(X[k][tr],groups))
        grid={'classifier__C':[.001,.01,.1,1.,10.],'classifier__class_weight':[None,'balanced']}
        search=GridSearchCV(clone(models['C8' if k=='C1' else k]),grid,cv=cv,scoring='roc_auc',error_score='raise',n_jobs=1)
        return search.fit(X[k][tr],y[tr]).best_estimator_
    models['C1']=fit('C1',np.ones(len(y),bool),t.subtype)
    thresholds=[]
    for k,s in [('C0','expression'),('C8','codonbert'),('C1',None)]:
        z=read(I/'C1/LogisticRegression.tsv').rename(columns={'fold':'outer_test_fold','p0':'predicted_cancer_probability'}) if s is None else oo[oo.method==s]
        for col in ['sample_id','label','outer_test_fold']:
            assert z[col].tolist()==t[col].tolist()
        p=t[k]=z.predicted_cancer_probability.values
        m=models[k]
        assert list(m.classes_)==[0,1] and m['scale'].n_samples_seen_==373
        if s is None:
            joblib.dump(m,M/'C1.joblib')
        print(k,m)
        neg=np.sort(p[y==0])
        thresholds.append([k,roc_auc_score(y,p),.5,*[np.nextafter(neg[int(np.ceil(q*len(neg)))-1],np.inf) for q in [.9,.95]]])
    save(pd.DataFrame(thresholds,columns=['method','OOF_AUC','default','sp90','sp95']),'thresholds')
    save(t,'cancer_oof')
    print('locked')
    rows=[]
    for source in sorted(t.source.unique()):
        test=(t.source==source).values
        for k in X:
            m=fit(k,~test,y[~test])
            joblib.dump(m,M/f'{source}_{k}.joblib')
            p=m.predict_proba(X[k][test])[:,1]
            for sid,a,b in zip(t.sample_id[test],y[test],p):
                rows.append([source,k,sid,a,b])
        save(pd.DataFrame(rows,columns=['source','method','sample_id','label','score']),'center_predictions')
        print(source)
if __name__=='__main__':
    train()
