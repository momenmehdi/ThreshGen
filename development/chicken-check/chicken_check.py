#!/usr/bin/env python3
# Usage: python chicken_check.py DATA_DIR TABLE_DIR
#   DATA_DIR   f9_ok.bed, f9_ok.bim, f9_ok.fam and Phenotype.xlsx
#   TABLE_DIR  tables of the first version of the study (not in this repository),
#              used only by the comparison at the end
import sys

# ---- part 1 ----

import numpy as np, pandas as pd, os
D=sys.argv[1]+'/'
fam=pd.read_csv(D+'f9_ok.fam',sep=r'\s+',header=None); bim=pd.read_csv(D+'f9_ok.bim',sep=r'\s+',header=None)
n,m=len(fam),len(bim); b=n//4+(n%4>0)
raw=np.fromfile(D+'f9_ok.bed',dtype=np.uint8); assert raw[0]==108 and raw[1]==27 and raw[2]==1
raw=raw[3:].reshape(m,b)
lut=np.array([2,-1,1,0],dtype=np.int8)
G8=np.empty((m,n),np.int8)
for k in range(4):
    idx=np.arange(k,n,4); G8[:,idx]=lut[(raw[:,:len(idx)]>>(2*k))&3]
print(n,m,'missing rate',(G8<0).mean())
ch=bim[0].astype(int).values
for c in (0,28,29,30):
    s=G8[ch==c]; het=(s==1).mean(0); print('chr',c,s.shape[0],'het quantiles',np.quantile(het,[0,.1,.25,.5,.75,.9,1]).round(3),'miss',(s<0).mean().round(3))
ph=pd.read_excel(D+'Phenotype.xlsx',na_values='NA'); print(ph.shape,list(ph.columns)); print(ph.describe().T[['count','mean','std','min','max']].round(2))
print(ph.head(3)); print('id overlap',len(set(ph.iloc[:,-1].astype(str))&set(fam[1].astype(str))), [c for c in ph.columns if 'ample' in str(c)])
zh=(G8[ch==29]==1).mean(0); print(np.histogram(zh,bins=20))

# ---- part 2 ----

import os, time
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ[v]='1'
from scipy.special import expit, ndtr, ndtri
from scipy.optimize import brentq
ph2=ph.copy(); ph2['Sample']=ph2.Sample.astype(int).astype(str); ids=fam[1].astype(str).values
P=ph2.set_index('Sample').reindex(ids); print('birds with phenotype record',P.BW2.notna().sum(), 'overlap',len(set(ids)&set(ph2.Sample)))
g=G8.astype(np.float32).T; p=g.mean(0)/2; k=(p>0)&(p<1)
def vr(sel):
    M=g[:,sel]; q=p[sel]; Z=M-2*q; return (Z@Z.T/(2*(q*(1-q)).sum())).astype(float)
G=vr(k)+0.05*np.eye(n)
auto=(ch>=1)&(ch<=28); Ga=vr(k&auto)+0.05*np.eye(n)
sex=(zh>0.18).astype(float)   # 1 = heterozygous on Z (male, ZZ), 0 = hemizygous (female)
wsn=(ch==30)&(((G8==1).mean(1))<2); print('male',int(sex.sum()),'female',int((1-sex).sum()),'near cut',int(((zh>.15)&(zh<.2)).sum()))
print('SNPs on Z share',(ch[k]==29).mean().round(3),'corr of G block with sex: mean G within/between',G[np.ix_(sex==1,sex==1)].mean().round(3),G[np.ix_(sex==0,sex==0)].mean().round(3),G[np.ix_(sex==1,sex==0)].mean().round(3))
rows=[]
for t in P.columns:
    y=P[t].values; o=~np.isnan(y); s=sex[o]; yy=y[o]
    z=(yy-yy.mean())/yy.std(ddof=1); r=[]
    for zp in (.1,.25,.5,.75):
        a=brentq(lambda a: expit(a-1.5*z).mean()-zp,-20,20); q=expit(a-1.5*z); r+= [q[s==0].mean(),q[s==1].mean()]
    rows.append([t,o.sum(),yy[s==1].mean(),yy[s==0].mean(),np.corrcoef(yy,s)[0,1]]+r)
sx=pd.DataFrame(rows,columns=['trait','n','mean_ZZ','mean_ZW','r_sex','pF10','pM10','pF25','pM25','pF50','pM50','pF75','pM75']); print(sx.round(3).to_string())

# ---- part 3 ----

import multiprocessing as mp
os.makedirs('.cache',exist_ok=True)
def gibbs_lin(W,Y,x,lam,rng,nit=3000,bi=500,nu=4,S=1.):
    """W eigvecs, lam eigvals of G_tt, Y n x k ; prior scale S=1, df=4 as in the first version of the study. returns G_tt^-1 E[u]"""
    yt=W.T@Y; xt=(W.T@x)[:,None]; N,kk=Y.shape; L=lam[:,None]
    b=np.zeros(kk); u=np.zeros((N,kk)); va=np.ones(kk); ve=np.ones(kk); acc=np.zeros((N,kk)); xx=(xt**2).sum()
    for it in range(nit):
        b=(xt*(yt-u)).sum(0)/xx+rng.standard_normal(kk)*np.sqrt(ve/xx)
        r=yt-xt*b; C=1/(1/ve+1/(L*va)); m=C*r/ve; u=m+np.sqrt(C)*rng.standard_normal((N,kk))
        ve=(((r-u)**2).sum(0)+nu*S)/rng.chisquare(N+nu,kk); va=((u**2/L).sum(0)+nu*S)/rng.chisquare(N+nu,kk)
        if it>=bi: acc+=m
    return W@(acc/(nit-bi)/L)
def gibbs_thr(W,yo,lam,rng,nit=3000,bi=500,nu=4,S=1.):
    K=int(yo.max())+1; N=len(yo); tau=np.concatenate([[-np.inf],np.linspace(0,K-2,K-1) if K>2 else [0.],[np.inf]])
    b=0.;u=np.zeros(N);va=1.;acc=np.zeros(N)
    for it in range(nit):
        eta=b+u; lo=ndtr(tau[yo]-eta); hi=ndtr(tau[yo+1]-eta); q=np.clip(lo+(hi-lo)*rng.random(N),1e-12,1-1e-12); l=eta+ndtri(q)
        b=(l-u).mean()+rng.standard_normal()/np.sqrt(N)
        r=W.T@(l-b); C=1/(1+1/(lam*va)); m=C*r; ur=m+np.sqrt(C)*rng.standard_normal(N); u=W@ur
        va=((ur**2/lam).sum()+nu*S)/rng.chisquare(N+nu)
        for j in range(1,K-1):
            a0=max(l[yo==j].max(),tau[j]) if (yo==j).any() else tau[j]; a1=min(l[yo==j+1].min(),tau[j+2]) if (yo==j+1).any() else tau[j+2]
            if np.isfinite(a0) and np.isfinite(a1) and a0<a1: tau[j+1]=rng.uniform(a0,a1)
        if it>=bi: acc+=m/lam
    return W@(acc/(nit-bi))
ZP=(.1,.25,.5,.75)
def rr(p,t,s):
    f=lambda v: v-np.where(s==1,v[s==1].mean(),v[s==0].mean())
    return np.corrcoef(p,t)[0,1], np.corrcoef(f(p),f(t))[0,1]
def job(a):
    t,rep,(seed)=a; rng=np.random.default_rng(seed); y=P[t].values; o=np.where(~np.isnan(y))[0]; yy=y[o]; z=(yy-yy.mean())/yy.std(ddof=1); N=len(o)
    fold=rng.permutation(np.arange(N)%5); out=[]
    zi={}
    for zp in ZP:
        a0=brentq(lambda a: expit(a-1.5*z).mean()-zp,-20,20); q=expit(a0-1.5*z)
        ids0=rng.choice(N,round(N*zp),replace=False,p=q/q.sum()); w=yy.copy(); w[ids0]=0; zi[zp]=w
    for f in range(5):
        tr=o[fold!=f]; te=o[fold==f]; itr=fold!=f; T=yy[fold==f]; s=sex[te]; lam,W=np.linalg.eigh(G[np.ix_(tr,tr)]); one=np.ones(len(tr))
        cols=[];lab=[]
        def add(v,name,zp,std=False):
            cols.append((v-v.mean())/v.std() if std else v); lab.append((name,zp))
        add(np.log(yy[itr]),'full_log_std',0,True)
        for zp in ZP:
            w=zi[zp][itr]; pmin=w[w>0].min(); w2=np.where(w==0,pmin,w)
            add(np.log(w+.5),'A_paper log(y+0.5)',zp); add(np.log(w+.5),'A log(y+0.5), standardized',zp,True)
            add(np.log(w2),'A zeros=min, paper prior',zp); add(np.log(w2),'A zeros=min, standardized',zp,True)
        al=gibbs_lin(W,np.column_stack(cols),one,lam,rng); pr=G[np.ix_(te,tr)]@al
        for j,(nm,zp) in enumerate(lab): out.append((t,rep,f,zp,nm)+rr(pr[:,j],T,s))
        for zp in ZP:
            w=zi[zp][itr]; pos=w[w>0]; br=np.unique(np.concatenate([[0],np.quantile(pos,[.5,.8])])); yo=np.searchsorted(br,w,side='left')
            out.append((t,rep,f,zp,'B threshold')+rr(G[np.ix_(te,tr)]@gibbs_thr(W,yo,lam,rng),T,s))
        out.append((t,rep,f,0,'sex only',np.corrcoef(s,T)[0,1],np.nan))
    return out
t0=time.time(); r=job(('BW2',0,1)); print('one job s',time.time()-t0)
print(pd.DataFrame(r).groupby([4,3])[[5,6]].mean().round(3))

# ---- part 4 ----

tr=[t for t in P.columns if t!='BW14']; jobs=[(t,r,1000*i+r) for i,t in enumerate(tr) for r in range(5)]
cn=['trait','rep','fold','zero','model','r','r_within_sex']; t0=time.time(); pids=[]
for w in range(4):
    pid=os.fork()
    if pid==0:
        code=1
        try:
            pd.DataFrame([x for j in jobs[w::4] for x in job(j)],columns=cn).to_csv(f'.cache/chk_{w}.csv',index=False); code=0
        finally: os._exit(code)
    pids.append(pid)
print([os.waitpid(p_,0)[1] for p_ in pids])
R=pd.concat([pd.read_csv(f'.cache/chk_{w}.csv') for w in range(4)]); R.to_csv('chicken_check_byfold.csv',index=False)
print('min',(time.time()-t0)/60,len(R))
R['grp']=R.trait.str[:2]
print(R.pivot_table(index=['model','zero'],columns='grp',values=['r','r_within_sex']).round(3).to_string())
print(R[R.model.isin(['sex only','full_log_std'])].pivot_table(index='trait',columns='model',values=['r','r_within_sex']).round(3).to_string())
A=pd.concat([pd.read_csv(f'{sys.argv[2]}/{g_}_liability_paper_table.csv').assign(g=g_) for g_ in ('BW','SC','SL')],ignore_index=True)
M3=['A: Linear','B: Threshold','C: Hurdle']
for c in M3: A[c]=A[c].str.split(' ').str[0].astype(float)
A['zero']=A['Zeros (%)']/100
print(A.groupby(['g','zero'])[M3].mean().round(3)); print(A.assign(best=A[M3].idxmax(axis=1)).groupby(['zero','best']).size())
q=R[R.zero>0].groupby(['trait','zero','model']).r.mean().unstack(); A2=A.set_index(['Trait','zero']).reindex(q.index); q['paperA']=A2['A: Linear']; q['paperB']=A2['B: Threshold']; q['paperC']=A2['C: Hurdle']
print('mean abs diff my A vs paper',(q['A_paper log(y+0.5)']-q.paperA).abs().mean(),'B',(q['B threshold']-q.paperB).abs().mean())
for nm,d in {'B-A(min,std)':q['B threshold']-q['A zeros=min, standardized'],'B-A(min,paper prior)':q['B threshold']-q['A zeros=min, paper prior'],'B-A(paper)':q['B threshold']-q['A_paper log(y+0.5)'],'paperC-A(min,std)':q.paperC-q['A zeros=min, standardized']}.items(): print(nm); print(d.groupby('zero').agg(['mean','min','max',lambda v:(v>0).sum()]).round(3))

