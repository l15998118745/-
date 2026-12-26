from paths import *
import csv, hashlib, json, numpy as np, sys
def rows(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def save(p,data):
 p.parent.mkdir(exist_ok=True,parents=True)
 with p.open('w') as f:
  w=csv.DictWriter(f,list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def fasta():
 d={}
 for line in (V/'accepted_cds.rna.fa').read_text().splitlines():
  if line.startswith('>'):
   k=line[1:].split()[0];assert k not in d;d[k]=''
  else:d[k]+=line
 return d
genes=(E/'gene_ids.txt').read_text().splitlines()
ids=(E/'cancer373/sample_ids.txt').read_text().splitlines()
def weights():
 x=np.load(E/'cancer373/expression_aligned.npy').T.copy()
 return x/x.sum(1,keepdims=True)
def ready(p):
 p.mkdir(exist_ok=True,parents=True)
 return p
