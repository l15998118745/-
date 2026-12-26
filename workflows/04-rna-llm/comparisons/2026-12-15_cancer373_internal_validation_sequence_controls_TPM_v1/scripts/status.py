from paths import *
import json
def status():
 parts=list(RESULTS.glob('gene_features/C5a_*/codonbert_embeddings/parts/part_*/summary.json'))
 counts={k:len(list((RESULTS/k).glob('*/summary.tsv'))) for k in ['binary','fiveclass']}
 counts.update(parts=len(parts),pooled=len(list(RESULTS.glob('gene_features/C5a_*/pooled/summary.json'))))
 failures=[]
 for f in (LOGS/'slurm').glob('*.err'):
  for line in f.read_text(errors='replace').splitlines():
   if any(x in line for x in ['Traceback','Error:','Killed','oom_kill','CANCELLED']):failures.append([f.name,line[:150]])
 return dict(counts=counts,errors=failures[:6],complete=(RESULTS/'comparisons/COMPLETE').exists())
if __name__=='__main__':print(json.dumps(status()))
