from paths import RESULTS as R, FIGURES, TASK
import csv, math, json
def read(name):
    with (R/(name+'.tsv')).open() as f: return list(csv.DictReader(f,delimiter='\t'))
g=read('gut_predictions')
points=read('individual')
rows=read('auroc')
assert len(g)==len(set(t['samples'] for t in g))==401 and len(points)==19 and len(rows)==7
search=read('search')
assert len(search)==160 and sum(x['selected']=='True' for x in search)==16
for t in points:
    k=t['method']
    pos=[float(x[k]) for x in g if x['label']=='1']
    neg=[float(x[k]) for x in g if x['label']=='0']
    assert len(pos)==284 and len(neg)==117 and all(0<=x<=1 for x in pos+neg)
    auc=sum((x>y)+0.5*(x==y) for x in pos for y in neg)/len(pos)/len(neg)
    assert abs(auc-float(t['AUROC']))<1e-12
labels=['Log expression','Normalized weights','Random projection','Permuted gene mapping','Shuffled codon order','Codon frequencies','CodonBERT']
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1050" height="510" viewBox="0 0 1050 510"><rect width="100%" height="100%" fill="white"/><g font-family="Arial,sans-serif" fill="#193449">']
def label(x,y,s,size=15):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}">{s}</text>')
def line(x,y,u,v,c,w):
    svg.append(f'<line x1="{x}" x2="{u}" y1="{y}" y2="{v}" stroke="{c}" stroke-width="{w}"/>')
label(25,37,'Cancer373 to Gut   /   PDAC vs HD',24)
label(25,74,'Representation')
label(300,74,'Gut AUROC')
label(710,74,'C8 minus control')
for i,(row,title) in enumerate(zip(rows,labels)):
    k=row['method']
    pts=[float(x['AUROC']) for x in points if x['method'].split('_')[0]==k]
    assert len(pts)==int(row['n']) and abs(sum(pts)/len(pts)-float(row['estimate']))<1e-12
    y=108+i*48
    label(25,y+5,k+'   '+title)
    for j,cols in enumerate([('estimate','low','high'),('C8_minus','delta_low','delta_high')]):
        if j and k=='C8': continue
        a,l,h=[float(row[f]) for f in cols]
        lo=min([.5]+[float(z[cols[1]]) for z in rows]) if not j else min([-.03]+[float(z[cols[1]]) for z in rows])
        hi=max([.9 if not j else .2]+[float(z[cols[2]]) for z in rows])
        def xx(x): return 300+410*j+210*(x-lo)/(hi-lo)
        if i==0:
            for v in ([.5,.6,.7,.8,.9] if not j else [-.1,0,.1,.2]):
                if lo<=v<=hi:
                    line(xx(v),90,xx(v),415,'#8299ad' if v==0 else '#e1e8ee',1)
                    label(xx(v)-10,435,f'{v:.1f}',13)
        color='#008777' if k=='C8' else '#245b91'
        line(xx(l),y,xx(h),y,color,3)
        svg.append(f'<circle cx="{xx(a)}" cy="{y}" r="6" fill="{color}"/>')
        label(523+410*j,y+5,f'{a:+.3f}' if j else f'{a:.3f}',16)
        if not j and len(pts)>1:
            for p in pts: svg.append(f'<circle cx="{xx(p)}" cy="{y+12}" r="3" fill="#cc6d25"/>')
label(25,466,'Lines show paired stratified bootstrap 95% intervals (2,000 draws). Orange dots show individual seeds.',14)
label(25,490,'C2, C4 and C5a use the mean of five AUROCs. Intervals condition on fitted models and seeds.',14)
(FIGURES/'gut.svg').write_text('\n'.join(svg+['</g></svg>']))
import xml.etree.ElementTree as ET
ET.parse(FIGURES/'gut.svg')
print('PASS: 19 prediction columns, 401 samples, 16 grid searches, direct pair counts, seed means, SVG')
