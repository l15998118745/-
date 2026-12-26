from common import *
import itertools
def write_features(name,a,labels=None):
 p=ready(RESULTS/'sample_features'/name)
 assert a.shape[0]==373 and np.isfinite(a).all()
 np.save(p/'sample_vectors.npy',a)
 (p/'sample_ids.txt').write_text('\n'.join(ids)+'\n')
 print(name,a.shape)
def project(name,m,labels=None):
 p=ready(RESULTS/'gene_features'/name)
 assert len(m)==len(genes) and np.isfinite(m).all()
 np.save(p/'gene_features.npy',m)
 (p/'gene_ids.txt').write_text('\n'.join(genes)+'\n')
 if labels:(p/'columns.txt').write_text('\n'.join(labels)+'\n')
 write_features(name,(w@m).astype('f'))
w=weights()
assert (RESULTS/'input_qc/checks.tsv').exists()
np.testing.assert_allclose(w.sum(1),1)
if sys.argv[1]=='base':
 write_features('C1',w)
 for s in seeds:
  project(f'C2_{s}',np.random.default_rng(s).standard_normal((5301,768))/np.sqrt(768))
  perm=np.load(B/f'controls/gene_permutation_{s}.npy')
  write_features(f'C4_{s}',(w@np.load(E/'gene_embeddings.npy').astype(float)[perm]).astype('f'))
 seq=fasta();lut=np.zeros(256,dtype=int)
 lut[list(b'ACGU')]=np.arange(4)
 encoded=[lut[np.frombuffer(seq[g].encode(),dtype=np.uint8)] for g in genes]
 for k,step in [(3,3)]+[(i,1) for i in range(1,7)]:
  m=np.zeros((5301,4**k))
  for i,a in enumerate(encoded):
   code=np.lib.stride_tricks.sliding_window_view(a,k)[::step]@(4**np.arange(k-1,-1,-1))
   m[i]=np.bincount(code,minlength=4**k)/len(code)
  np.testing.assert_allclose(m.sum(1),1)
  project('C7' if step==3 else f'C6_k{k}',m,[''.join(x) for x in itertools.product('ACGU',repeat=k)])
else:
 s=int(sys.argv[1]);assert s in seeds
 p=shuffled(s)/'pooled'
 assert [r['gene_id'] for r in rows(p/'gene_index.tsv')]==genes
 m=np.load(p/'gene_mean_embeddings.npy').astype(float)
 assert m.shape==(5301,768)
 write_features(f'C5a_{s}',(w@m).astype('f'))
 n=np.load(E/'gene_embeddings.npy').astype(float)
 sim=(n*m).sum(1)/np.linalg.norm(n,axis=1)/np.linalg.norm(m,axis=1)
 save(RESULTS/'embedding_analysis'/f'{s}.tsv',[dict(gene=g,cosine=c) for g,c in zip(genes,sim)])
