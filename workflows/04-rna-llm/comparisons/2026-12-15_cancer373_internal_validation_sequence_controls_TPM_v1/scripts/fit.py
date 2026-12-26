from common import *
import joblib, sklearn
from sklearn.decomposition import PCA
from sklearn.pipeline import Pipeline
from sklearn.model_selection import GridSearchCV
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, f_classif
sys.path.insert(0,str(T/'scripts'))
import classify_cancer373 as b
import classify_embedding_fiveclass as f
assert sklearn.__version__=='1.9.1'
def fit(x,y,folds,keys,mode,out,name):
 multi=mode=='fiveclass'
 inner=rows((F if multi else B)/'inner_validation_folds.tsv')
 families=f.FAMILIES if multi else ['LogisticRegression']
 pred={m:np.full((len(y),5 if multi else 1),np.nan) for m in (f.METHODS if multi else families)}
 report=[]
 for fold in range(1,6):
  tr=np.where(folds!=fold)[0];ts=np.where(folds==fold)[0]
  lookup={r['sample_id']:int(r['inner_validation_fold']) for r in inner if int(r['outer_fold'])==fold}
  assert set(lookup)==set(keys[tr])
  v=np.array([lookup[k] for k in keys[tr]])
  splits=[(np.where(v!=i)[0],np.where(v==i)[0]) for i in range(1,4)]
  best=-np.inf
  for family in families:
   dest=out/f'fold{fold}_{family}.joblib'
   if not dest.exists():
    if not multi and name!='C3':gs=b.search(x[tr],y[tr],splits,False,1)
    else:
     steps=[];dim=x.shape[1]
     if name=='C3':
      dim=min(128,min(len(a)-1 for a,_ in splits))
      steps.append(('pca',PCA(n_components=dim,svd_solver='randomized',random_state=11)))
     if multi:
      if family=='LogisticRegression':
       clf=f.LogisticRegression(max_iter=2500,class_weight='balanced',solver='lbfgs',random_state=f.SEED)
       grid={'clf__C':[.01,.1,1.]}
      elif family=='RBF_SVM':
       clf=f.SVC(kernel='rbf',probability=True,class_weight='balanced',random_state=f.SEED)
       grid={'clf__C':[.1,1.,10.]}
      else:
       clf=f.RandomForestClassifier(n_estimators=200,class_weight='balanced',max_features='sqrt',n_jobs=1,random_state=f.SEED)
       grid={'clf__min_samples_leaf':[1,3]}
      grid['select__k']=sorted(set(min(k,dim) for k in (50,200,768)))
      steps.extend([('select',SelectKBest(f_classif)),('scale',StandardScaler()),('clf',clf)])
     else:
      grid=b.PARAMETERS
      steps.extend([('scale',StandardScaler()),('classifier',b.LogisticRegression(solver='liblinear',l1_ratio=0.,max_iter=5000,random_state=b.SEED))])
     gs=GridSearchCV(Pipeline(steps),grid,cv=splits,scoring='f1_macro' if multi else 'roc_auc',error_score='raise',n_jobs=1).fit(x[tr],y[tr])
    assert np.isfinite(gs.best_score_)
    tmp=dest.with_suffix('.tmp')
    joblib.dump((gs.best_estimator_,gs.best_score_,gs.best_params_),tmp,compress=3);tmp.replace(dest)
   model,score,params=joblib.load(dest)
   pred[family][ts]=f.probabilities(model,x[ts]) if multi else model.predict_proba(x[ts])[:,1:]
   report.append(dict(fold=fold,family=family,inner_score=score,params=json.dumps(params)))
   if multi and score>best:best=score;pred['nested_selected'][ts]=pred[family][ts];winner=family
  print(mode,name,fold,flush=True)
  if multi:report.append(dict(fold=fold,family='nested_selected',inner_score=best,params=winner))
 save(out/'fit.tsv',report)
 summary=[]
 for m,p in pred.items():
  assert np.isfinite(p).all()
  save(out/f'{m}.tsv',[dict(sample_id=k,label=y[i],fold=folds[i],**{f'p{j}':a for j,a in enumerate(p[i])}) for i,k in enumerate(keys)])
  summary.append(dict(model=m,**(f.measure(y,p) if multi else b.metrics(y,p[:,0]))))
 save(out/'summary.tsv',summary)
if __name__=='__main__':
 name=sys.argv[1]
 x=weights() if name=='C3' else np.load(RESULTS/'sample_features'/name/'sample_vectors.npy')
 assert x.shape[0]==373 and np.isfinite(x).all()
 for mode in ['binary','fiveclass']:
  if mode=='binary' and name.startswith('C4_'):continue
  out=ready(RESULTS/mode/name)
  if (out/'summary.tsv').exists():continue
  if mode=='binary':
   r=rows(B/'sample_labels_and_folds.tsv')
   fit(x,np.array([int(t['label']) for t in r]),np.array([int(t['outer_test_fold']) for t in r]),np.array(ids),mode,out,name)
  else:
   r=rows(F/'outer_fold_assignments.tsv')
   fit(x[[int(t['embedding_source_row']) for t in r]],np.array([f.CLASSES.index(t['true_label']) for t in r]),np.array([int(t['outer_fold']) for t in r]),np.array([t['sample_id'] for t in r]),mode,out,name)
