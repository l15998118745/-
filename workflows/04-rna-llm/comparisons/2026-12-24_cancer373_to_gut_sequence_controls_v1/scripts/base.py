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
