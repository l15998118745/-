from common import *
import sklearn
print(sys.version,sklearn.__version__)
assert sklearn.__version__=='1.9.1'
seq=fasta()
assert len(genes)==len(set(genes))==len(seq)==5301 and set(genes)==set(seq)
assert genes==[r['gene_id'] for r in rows(V/'gene_embeddings/gene_index.tsv')]
x=np.load(E/'cancer373/expression_aligned.npy')
with TPM.open() as f:
 assert next(f).strip().split('\t')[1:]==ids
 data={a[0]:a[1:] for a in (l.split('\t') for l in f)}
assert len(data)==5312 and np.isfinite(x).all() and x.min()>=0
np.testing.assert_allclose(x,np.array([data[g] for g in genes],float),rtol=1e-6,atol=1e-7)
z=np.load(E/'gene_embeddings.npy')
assert np.array_equal(z,np.load(V/'gene_embeddings/gene_mean_embeddings.npy'))
np.testing.assert_allclose(weights()@z.astype(float),np.load(E/'cancer373/sample_vectors.npy'),rtol=1e-6,atol=1e-7)
b=rows(B/'sample_labels_and_folds.tsv'); f=rows(F/'outer_fold_assignments.tsv')
assert ids==[r['sample_id'] for r in b] and len(set(ids))==373
assert len(f)==275 and all(ids[int(r['embedding_source_row'])]==r['sample_id'] and b[int(r['embedding_source_row'])]['subtype']==r['true_label'] for r in f)
assert {r['sample_id'] for r in b if r['label']=='1'}=={r['sample_id'] for r in f}
for s in seeds:assert np.array_equal(np.load(B/f'controls/gene_permutation_{s}.npy'),np.random.default_rng(s).permutation(5301))
ref=json.loads((V/'codonbert_embeddings/parts/part_00/run_configuration.json').read_text())
model=PROJECT/'models/codonbert'
files={'model_weights':model/'pytorch_model.bin','model_config':model/'config.json','tokenizer_script':PROJECT/'source/benchmarks/utils/tokenizer.py','manifest':V/'codonbert_inputs/input_manifest.tsv'}
for k,p in files.items():assert sha(p)==ref[k+'_sha256'],k
used=[B/'oof_predictions.tsv',B/'summary_metrics.tsv',R/'pooled_OOF_comparison.tsv',*B.glob('controls/*.npy'),*F.glob('OOF_predictions*.tsv'),*L.glob('OOF_predictions*.tsv')]
save(PROVENANCE/'reused_results.tsv',[dict(path=str(p.relative_to(PROJECT)),sha256=sha(p)) for p in used])
sources=[*used,*files.values(),TPM,V/'accepted_cds.rna.fa',V/'gene_cds_mapping.tsv',V/'gene_embeddings/gene_index.tsv',E/'gene_ids.txt',E/'gene_embeddings.npy',E/'cancer373/sample_ids.txt',E/'cancer373/expression_aligned.npy',E/'cancer373/sample_vectors.npy',B/'sample_labels_and_folds.tsv',F/'outer_fold_assignments.tsv',B/'inner_validation_folds.tsv',F/'inner_validation_folds.tsv',*INF.glob('*.py'),T/'scripts/classify_cancer373.py',T/'scripts/classify_embedding_fiveclass.py']
save(PROVENANCE/'input_manifest.tsv',[dict(path=str(p.relative_to(PROJECT)),bytes=p.stat().st_size,sha256=sha(p)) for p in sources])
save(RESULTS/'input_qc/checks.tsv',[dict(genes=len(genes),binary=len(ids),fiveclass=len(f),sklearn=sklearn.__version__,status='passed')])
print('PASS')
