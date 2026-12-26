from train import *
frames=[]
for name in ['cancer373','gut']:
    x=read(I/(name+'_exp.tsv')).set_index('feature')
    if name=='cancer373':
        genes=x.index
    x=x.loc[genes]
    assert not x.T.duplicated().any()
    frames.append(x)
    print(name,'total min max',x.sum().min(),x.sum().max())
    print('retained mass', (x.loc[(E/'gene_ids.txt').read_text().splitlines()].sum()/x.sum()).describe())
a,b=frames
assert not pd.concat(frames,axis=1).T.duplicated().any()
print('No duplicate expression profiles')
def normalize(x):
    x=np.log1p(x.values)
    x-=x.mean(axis=0)
    return x/np.linalg.norm(x,axis=0)
r=normalize(a).T@normalize(b)
print('max log1p Pearson',r.max())
save(pd.DataFrame(dict(gut=b.columns,closest_cancer373=a.columns[r.argmax(0)],pearson_log1p=r.max(0))),'profile_check')
