from common import *
from collections import Counter
def digest(x):return hashlib.sha256(x.encode()).hexdigest()
assert (RESULTS/'input_qc/checks.tsv').exists()
seq=fasta()
for seed in seeds:
 out=ready(shuffled(seed)/'inputs')
 if (out/'passed.tsv').exists():continue
 rng=np.random.default_rng(seed); new={};qc=[]
 for g in genes:
  s=seq[g]; assert not len(s)%3 and set(s)<=set('ACGU')
  a=[s[i:i+3] for i in range(0,len(s),3)]
  mid=a[1:-1];rng.shuffle(mid);b=[a[0],*mid,a[-1]]
  assert a[::len(a)-1]==b[::len(b)-1] and Counter(a)==Counter(b)
  new[g]=''.join(b)
  qc.append(dict(gene=g,codons=len(a),changed=sum(x!=y for x,y in zip(a,b)),original_sha256=digest(s),rna_sha256=digest(new[g])))
 save(out/'sequence_qc.tsv',qc)
 manifest=rows(V/'codonbert_inputs/input_manifest.tsv')
 for file in {r['input_fasta'] for r in manifest}:
  with (out/file).open('w') as f:
   for r in manifest:
    if r['input_fasta']!=file:continue
    g=r['gene_id'];i=3*(int(r['start_codon_1based'])-1);j=3*int(r['end_codon_1based'])
    assert digest(seq[g][i:j])==r['rna_sha256']
    s=new[g][i:j];r['rna_sha256']=digest(s)
    print('>'+r['input_id'],s,sep='\n',file=f)
 save(out/'input_manifest.tsv',manifest)
 stat=dict(seed=seed,genes=len(qc),changed_genes=sum(r['changed']>0 for r in qc),changed_fraction=sum(r['changed'] for r in qc)/sum(r['codons'] for r in qc))
 save(out/'passed.tsv',[stat]);print(stat)
