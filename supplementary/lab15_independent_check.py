import numpy as np, pandas as pd
from scipy import stats
adg={('Standard','No'):[510,550,570,590,610,630,650,690],('Standard','Yes'):[540,570,600,620,640,660,690,720],
('High','No'):[580,610,640,660,680,700,730,760],('High','Yes'):[700,730,760,780,800,820,850,880]}
rows=[];i=1
for (p,s),v in adg.items():
    for x in v: rows.append([f'C{i:02d}',p,s,x]); i+=1
df=pd.DataFrame(rows,columns=['Calf','Protein','Supplement','ADG']); df.to_csv('calf_growth.csv',index=False)
y=df.ADG.values; gm=y.mean(); n=8
cell=df.groupby(['Protein','Supplement']).ADG.mean(); print(cell)
pa=df.groupby('Protein').ADG.mean(); sb=df.groupby('Supplement').ADG.mean()
SSA=16*((pa-gm)**2).sum(); SSB=16*((sb-gm)**2).sum()
SScell=n*((cell-gm)**2).sum(); SSAB=SScell-SSA-SSB
fitted=df.apply(lambda r: cell[(r.Protein,r.Supplement)],axis=1); res=y-fitted
SSE=(res**2).sum(); dfe=28; MSE=SSE/dfe
for nm,ss in [('Protein',SSA),('Supplement',SSB),('Interaction',SSAB)]:
    F=ss/MSE; print(nm,ss,round(F,4),stats.f.sf(F,1,dfe))
print('SSE',SSE,'MSE',MSE)
print('Shapiro',stats.shapiro(res)); 
groups=[df[(df.Protein==a)&(df.Supplement==b)].ADG for a,b in [('Standard','No'),('Standard','Yes'),('High','No'),('High','Yes')]]
print('Levene',stats.levene(*groups,center='median'))
ps=[]
for lv in ['Standard','High']:
    a=df[(df.Protein==lv)&(df.Supplement=='No')].ADG; b=df[(df.Protein==lv)&(df.Supplement=='Yes')].ADG
    t,p=stats.ttest_ind(b,a,equal_var=False); ps.append(p); print(lv,b.mean()-a.mean(),t,p)
o=np.argsort(ps); m=len(ps); adj=np.empty(m); run=0
for k,idx in enumerate(o): run=max(run,min(1,(m-k)*ps[idx])); adj[idx]=run
print('Holm',adj)
for g,(a,b) in zip(groups,[('S','N'),('S','Y'),('H','N'),('H','Y')]):
    se=g.std(ddof=1)/np.sqrt(8); h=stats.t.ppf(.975,7)*se; print(a,b,round(g.mean(),1),round(g.std(ddof=1),2),round(g.mean()-h,1),round(g.mean()+h,1))
