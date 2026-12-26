from fit import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
dest=ready(RESULTS/'comparisons')
full='--final' in sys.argv
groups=['C0','C1','C2','C3','C4','C5a',*[f'C6_k{i}' for i in range(1,7)],'C7','C8']
def boot(y,p,w):
 # Stratified resampling weights. Pairwise Mann-Whitney statistic with half credit for ties.
 values=[]
 for j in range(p.shape[1]):
  mask=y==(j if p.shape[1]>1 else 1)
  a=p[mask,j,None];c=p[~mask,j][None,:]
  u=(a>c).astype(float)+.5*(a==c)
  values.append(((w[:,mask]@u)*w[:,~mask]).sum(1)/u.size)
 return np.mean(values,axis=0)
def compare(multi):
 mode='fiveclass' if multi else 'binary'
 meta=rows(F/'outer_fold_assignments.tsv' if multi else B/'sample_labels_and_folds.tsv')
 keys=[t['sample_id'] for t in meta]
 y=np.array([f.CLASSES.index(t['true_label']) if multi else int(t['label']) for t in meta])
 fold=[int(t['outer_fold' if multi else 'outer_test_fold']) for t in meta]
 rng=np.random.default_rng(20261215)
 w=np.zeros((2000,len(y)))
 for k in np.unique(y):
  n=sum(y==k);w[:,y==k]=rng.multinomial(n,np.ones(n)/n,len(w))
 summary=[];bootstraps={};scores={}
 def add(name,model,data,source):
  d={r['sample_id']:r for r in data}
  assert len(data)==len(d)==len(keys) and set(keys)==set(d)
  data=[d[k] for k in keys]
  if source=='new':
   cols=[f'p{i}' for i in range(5 if multi else 1)]
   field='fold'
   assert np.array_equal([int(t['label']) for t in data],y)
  elif multi:
   cols=['prob_'+k for k in f.CLASSES];field='outer_fold'
   assert np.array_equal([f.CLASSES.index(t['true_label']) for t in data],y)
  else:
   cols=['predicted_cancer_probability'];field='outer_test_fold'
   assert np.array_equal([int(t['label']) for t in data],y)
  assert [int(t[field]) for t in data]==fold
  p=np.array([[float(t[c]) for c in cols] for t in data])
  assert np.isfinite(p).all() and p.min()>=0 and p.max()<=1
  metrics=f.measure(y,p) if multi else b.metrics(y,p[:,0])
  score=metrics['ROC_AUC' if multi else 'auroc']
  summary.append(dict(method=name,model=model,source=source,**metrics))
  if not multi or model=='nested_selected':
   scores[name]=score;bootstraps[name]=boot(y,p,w)
  return score
 if multi:
  ref=rows(R/'pooled_OOF_comparison.tsv')
  for name,path,tag in [('C0',L,'log2_TPM'),('C8',F,'TPM_weighted_embedding')]:
   for m in f.METHODS:
    score=add(name,m,rows(path/f'OOF_predictions_{m}.tsv'),'B7' if name=='C0' else 'B5')
    assert np.isclose(score,float(next(r['ROC_AUC'] for r in ref if r['model']==m and r['representation']==tag)))
 else:
  pred=rows(B/'oof_predictions.tsv')
  for r in rows(B/'summary_metrics.tsv'):
   m=r['method'];name={'expression':'C0','codonbert':'C8'}.get(m,m.replace('shuffled','C4'))
   score=add(name,'LogisticRegression',[t for t in pred if t['method']==m],'B4')
   assert np.isclose(score,float(r['auroc']))
 for path in sorted((RESULTS/mode).glob('*/summary.tsv')):
  for r in rows(path):
   m=r['model'];add(path.parent.name,m,rows(path.parent/f'{m}.tsv'),'new')
 save(dest/f'{mode}_summary.tsv',summary)
 comparisons=[]
 for group in groups:
  names=[n for n in scores if n==group or n.startswith(group+'_')]
  if full:assert len(names)==(5 if group in ['C2','C4','C5a'] else 1),(group,names)
  if not names:continue
  a=[scores[n] for n in names]
  delta=bootstraps['C8']-np.mean([bootstraps[n] for n in names],axis=0)
  lo,hi=np.quantile(delta,[.025,.975])
  comparisons.append(dict(method=group,runs=len(a),auc=np.mean(a),seed_sd=np.std(a,ddof=1) if len(a)>1 else '',C8_minus_method=scores['C8']-np.mean(a),low=lo,high=hi))
 save(dest/f'{mode}_paired.tsv',comparisons)
 print(mode,len(scores),flush=True)
 fig,ax=plt.subplots(figsize=(8,5.8))
 for i,r in enumerate(comparisons):
  ax.plot([r['low'],r['high']],[i,i],color='#47958e',lw=2)
  ax.scatter(r['C8_minus_method'],i,color='#16445a',s=32)
 ax.axvline(0,color='gray',ls='--');ax.set_yticks(range(len(comparisons)),[r['method'] for r in comparisons]);ax.invert_yaxis()
 ax.set_title('Cancer373  |  '+mode+'  |  '+('complete' if full else 'interim'))
 ax.set_xlabel('C8 minus control AUROC  (paired 95% bootstrap interval)')
 fig.tight_layout()
 for ext in ['pdf','png']:fig.savefig(FIGURES/f'{mode}_paired.{ext}',dpi=180)
 plt.close(fig)
for multi in (False,True):compare(multi)
if full:
 save(dest/'embedding_similarity.tsv',[dict(seed=s,mean=np.mean([float(t['cosine']) for t in rows(RESULTS/'embedding_analysis'/f'{s}.tsv')])) for s in seeds])
 (dest/'COMPLETE').write_text('Verified all controls and OOF alignments.\n')
if full:
 meta=TASK/'task.json'
 config=json.loads(meta.read_text())
 config['status']='complete'
 meta.write_text(json.dumps(config,indent=2)+'\n')
