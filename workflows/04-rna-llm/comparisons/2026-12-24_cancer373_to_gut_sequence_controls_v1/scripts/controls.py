from paths import PROVENANCE
from base import *
D=I/'internal'
O=I/'original'
genes=(E/'gene_ids.txt').read_text().splitlines()
names=[f'{a}_{s}' for a in ['C2','C4','C5a'] for s in [11,23,37,53,71]]+['C7']
def matrix(k):
    d=D/'gene_features'/k
    if k.startswith('C4'):
        seed=int(k.split('_')[1])
        perm=np.load(B/f'controls/gene_permutation_{seed}.npy')
        np.testing.assert_array_equal(perm,np.random.default_rng(seed).permutation(5301))
        return np.load(E/'gene_embeddings.npy').astype(float)[perm]
    if k.startswith('C5a'):
        assert read(d/'pooled/gene_index.tsv').gene_id.tolist()==genes
        return np.load(d/'pooled/gene_mean_embeddings.npy').astype(float)
    assert (d/'gene_ids.txt').read_text().splitlines()==genes
    m=np.load(d/'gene_features.npy')
    if k=='C7':
        assert m.shape==(5301,64)
        np.testing.assert_allclose(m.sum(1),1)
    return m
def features(k,w):
    return (w@matrix(k)).astype('f')
def fit():
    print(sys.version,sklearn.__version__)
    ids,X=data('cancer373')
    t=read(B/'sample_labels_and_folds.tsv')
    assert ids==t.sample_id.tolist() and t.subtype.tolist()==read(I/'metadata_long.tsv').set_index('sample_id').loc[ids].disease.tolist()
    y=t.label.values
    assert len(y)==373 and y.sum()==275 and np.array_equal(y,t.subtype!='NC')
    cv=list(StratifiedKFold(3,shuffle=True,random_state=20261403).split(y,t.subtype))
    for n,(_,ix) in enumerate(cv,1): t.loc[ix,'full_cv']=n
    save(t,'train_folds')
    grid={'classifier__C':[.001,.01,.1,1.,10.],'classifier__class_weight':[None,'balanced']}
    ref=joblib.load(B/'models/codonbert_full_data.joblib')
    rows=[]; searches=[]
    oo=read(B/'oof_predictions.tsv')
    for k in names:
        d=D/'sample_features'/k
        assert (d/'sample_ids.txt').read_text().splitlines()==ids
        x=np.load(d/'sample_vectors.npy')
        rec=features(k,X['C1'])
        np.testing.assert_allclose(rec,x,atol=1e-7,rtol=1e-6)
        if k.startswith('C4'):
            z=oo[oo.method==k.replace('C4','shuffled')].rename(columns={'predicted_cancer_probability':'p0','outer_test_fold':'fold'})
        else: z=read(D/'binary'/k/'LogisticRegression.tsv')
        assert z.sample_id.tolist()==ids and np.array_equal(z.label,y) and np.array_equal(z.fold,t.outer_test_fold)
        neg=np.sort(z.p0.values[y==0])
        rows.append([k,roc_auc_score(y,z.p0),.5,*[np.nextafter(neg[j],np.inf) for j in [88,93]]])
        fit=GridSearchCV(clone(ref),grid,cv=cv,scoring='roc_auc',error_score='raise',n_jobs=1).fit(x,y)
        frame=pd.DataFrame(fit.cv_results_)
        frame['method']=k
        frame['selected']=frame.index==fit.best_index_
        searches.append(frame)
        joblib.dump(fit.best_estimator_,M/(k+'.joblib'))
        print(k,abs(rec-x).max(),fit.best_params_)
    save(pd.concat(searches),'search')
    orig=read(O/'thresholds.tsv')
    save(pd.concat([orig,pd.DataFrame(rows,columns=orig.columns)]),'thresholds')
if __name__=='__main__': fit()
