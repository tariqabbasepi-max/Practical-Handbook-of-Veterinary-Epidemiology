import math, numpy as np
from math import comb
print("== Lab 09 prevalence ==")
def nprev(N,P,e,z=1.96):
    n0=z*z*P*(1-P)/e**2; n=n0/(1+(n0-1)/N); return n0,n,math.ceil(n)
for lab,(N,P,e) in {"worked":(240,.1,.05),"C1":(240,.2,.05),"C2":(240,.1,.07),"C3":(240,.5,.05)}.items():
    print(lab, [round(x,4) for x in nprev(N,P,e)])
print("9/88", 9/88*100)
# precision with n=60
n=60;N=240;P=.1
print("prec60", 1.96*math.sqrt(P*(1-P)/n)*math.sqrt((N-n)/(N-1)), "no-fpc", 1.96*math.sqrt(P*(1-P)/n))
print("== Lab 09 detection ==")
def pmiss(N,D,n):
    if n>N-D: return 0.0
    return comb(N-D,n)/comb(N,n)
def approx(N,D,C): return (1-(1-C)**(1/D))*(N-(D-1)/2)
def exact(N,D,C):
    for n in range(1,N+1):
        if 1-pmiss(N,D,n)>=C: return n
for lab,(N,D,C) in {"worked":(60,3,.95),"D1":(60,1,.95),"D2":(60,6,.95),"D3":(60,3,.90)}.items():
    a=approx(N,D,C); e=exact(N,D,C)
    print(lab,"approx",round(a,3),math.ceil(a),"exact",e,"det@exact",round(1-pmiss(N,D,e),4),"det@exact-1",round(1-pmiss(N,D,e-1),4))
print("25 calves D=3", 1-pmiss(60,3,25))
print("== Lab 11 ==")
hb=[10.2,11.4,12.1,9.8,10.9,11.8,10.6,12.4,11.0,9.5,11.3,10.7,12.0,10.0,11.6,10.4,11.1,12.5,9.9,11.7]
m=np.mean(hb); s=np.std(hb,ddof=1); print("mean",m,"sd",s,"RI",m-1.96*s,m+1.96*s)
print("pct", np.percentile(hb,2.5), np.percentile(hb,97.5))
TP,FN,FP,TN=36,4,16,144; N=200
se=TP/(TP+FN); sp=TN/(TN+FP); print("Se",se,"Sp",sp,"PPV",TP/(TP+FP),"NPV",TN/(TN+FN),"AP",(TP+FP)/N,"acc",(TP+TN)/N,"RG",((TP+FP)/N+sp-1)/(se+sp-1))
for prev in (.02,.2):
    d=1000*prev; nd=1000-d; tp=.9*d; tn=.9*nd; fn=d-tp; fp=nd-tn
    print(prev,tp,fp,fn,tn,"PPV",tp/(tp+fp)*100,"NPV",tn/(tn+fn)*100)
pos=[0.34,0.46,0.58,0.65,0.72,0.81,0.92,1.03,1.15,1.28]; neg=[0.12,0.18,0.24,0.30,0.38,0.43,0.49,0.55,0.69,0.85]
ths=[1.30]+sorted(set(pos+neg),reverse=True)+[0.0]
pts=[]
for t in ths:
    tp=sum(x>=t for x in pos); fp=sum(x>=t for x in neg); pts.append((t,tp,fp,tp/10-fp/10))
for p in pts: print(p)
auc=0
for a,b in zip(pts[:-1],pts[1:]):
    auc+=(b[2]/10-a[2]/10)*(b[1]/10+a[1]/10)/2
mw=sum((p>q)+0.5*(p==q) for p in pos for q in neg)/100
print("AUC trap",auc,"MW",mw,"maxJ",max(p[3] for p in pts))
print("== Lab 06 ==")
A=[0,1,5,14,18,10,5,2,1,0,0,0,0,0,0];B=[1,3,1,0,2,6,9,4,1,3,8,12,6,2,0]
print(sum(A),sum(B),4/sum(A)*100,5/sum(B)*100, A.index(max(A))+1, B.index(max(B))+1)
print("== Lab 05 ==")
print((8/80*100+1/20*100)/2,(3/20*100+8/80*100)/2,"C,D",(10+0)/2,(15+5)/2, "SMR E",12/(60*.1+80*.05)*100,"F",9/(40*.1+120*.05)*100, 9/160*100)
print("== Lab 08 ==", 24/80, 12/120, 36/200)
print("== Lab 14 ==", 4/10, 1/4, 1/5, 6/4, 4/6, 2/4, (390+450)/2, (6+8+10)/3)
# UTM zone
lon=71.68; print("UTM zone", int((lon+180)//6)+1)
