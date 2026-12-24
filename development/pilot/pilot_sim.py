
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import numpy as np, sys, time, json
from scipy.stats import norm
from scipy.special import ndtr, ndtri, expit
from scipy.optimize import minimize_scalar, brentq

def genotypes(rng, nchr=20, m=100, nanc=8, nf=240, ncross=120, nk=10):
    H=[];K=[]
    for c in range(nchr):
        p=rng.beta(1,1,m)*.9+.05
        anc=(rng.random((nanc,m))<p).astype(np.int8)
        def mosaic(n,rate):
            sw=rng.random((n,m))<rate; sw[:,0]=True
            new=rng.integers(0,nanc,(n,m)); idx=np.maximum.accumulate(np.where(sw,np.arange(m),0),axis=1)
            return anc[np.take_along_axis(new,idx,1),np.arange(m)]
        h=mosaic(2*nf,.1).reshape(nf,2,m)
        s=np.repeat(np.arange(ncross),nk); d=s+ncross
        def gam(par):
            n=len(par); start=rng.integers(0,2,(n,1)); x=(rng.random((n,m))<.01).cumsum(1)
            ph=(start+x)%2
            return h[par[:,None],ph,np.arange(m)]
        K.append(gam(s)+gam(d))
    M=np.concatenate(K,1).astype(float); M=M[:,M.std(0)>0]
    return M

def reml(y,X,G):
    d,U=np.linalg.eigh(G); d=np.maximum(d,1e-6)
    yt=U.T@y; Xt=U.T@X; n,p=X.shape
    def f(h,full=False):
        w=1/(h*d+1-h); XW=Xt.T*w; A=XW@Xt; b=np.linalg.solve(A,XW@yt); r=yt-Xt@b
        s2=(w*r*r).sum()/(n-p)
        if full: return b, U@(h*w*r), s2*h, s2*(1-h)
        return .5*((n-p)*np.log(s2)-np.log(w).sum()+np.linalg.slogdet(A)[1])
    h=minimize_scalar(f,bounds=(.001,.99),method="bounded").x
    return f(h,True)            # b, alpha = G^-1 u_hat, vg, ve

def rtn(rng,mu,sd,lo,hi):
    a=ndtr((lo-mu)/sd); b=ndtr((hi-mu)/sd); u=a+(b-a)*rng.random(len(mu))
    return mu+sd*ndtri(np.clip(u,1e-12,1-1e-12))

def gibbs(rng,lo,hi,X,eig,fix_ve,obs=None,y=None,it=1500,burn=300):
    """latent Gaussian model; lo/hi bounds; obs=True rows observed exactly."""
    d,U=eig; n,p=X.shape; ve=.7;vg=.3
    l=np.where(np.isfinite(lo)&np.isfinite(hi),(np.where(np.isfinite(lo),lo,0)+np.where(np.isfinite(hi),hi,0))/2,np.where(np.isfinite(lo),lo+.5,hi-.5))
    if obs is not None: l=np.where(obs,y,l)
    L=np.linalg.cholesky(np.linalg.inv(X.T@X)); XtXi=L@L.T
    u=np.zeros(n);b=XtXi@(X.T@l); B=np.zeros(p);A=np.zeros(n);k=0;H=0;VG=0;VE=0
    for t in range(it):
        b=XtXi@(X.T@(l-u))+np.sqrt(ve)*L@rng.standard_normal(p); xb=X@b
        r=U.T@(l-xb); c=1/(1/ve+1/(vg*d)); ut=c*r/ve+np.sqrt(c)*rng.standard_normal(n); u=U@ut
        vg=((ut*ut/d).sum()+4*.3*.5)/rng.chisquare(n+4)
        mu=xb+u
        if not fix_ve: e=l-mu; ve=((e*e).sum()+4*.7*.5)/rng.chisquare(n+4)
        else: ve=1.
        s=rtn(rng,mu,np.sqrt(ve),lo,hi); l=s if obs is None else np.where(obs,y,s)
        if t>=burn: B+=b;A+=ut/d;k+=1;H+=vg/(vg+ve);VG+=vg;VE+=ve
    return B/k,U@(A/k),VG/k,VE/k

def one(job):
    mech,rg,pz,rep,h2=job; rng=np.random.default_rng([rep,int(1000*pz),int(100*rg),{"hurdle":0,"hard":1,"soft":2}[mech],int(100*h2)])
    M=genotypes(np.random.default_rng([99,rep])); n=len(M)
    Z=M-M.mean(0); G=Z@Z.T; G*=n/np.trace(G); G+=.01*np.eye(n)
    q=rng.choice(M.shape[1],200,replace=False)
    def bv(): g=Z[:,q]@rng.standard_normal(200); return (g-g.mean())/g.std()
    g2=bv(); gi=bv(); gi-=g2*(g2@gi)/(g2@g2); gi/=gi.std(); g1=rg*g2+np.sqrt(1-rg**2)*gi
    sex=np.repeat([0.,1.],n//2); rng.shuffle(sex); sx=sex-.5
    s=np.sqrt(h2); se=np.sqrt(1-h2); sexeff=1.0
    w=s*g2+se*rng.standard_normal(n)+sexeff*sx      # standardised log-scale trait
    m0,sd0=(3.,.6) if mech=="hurdle" else (6.9,.15)
    if mech=="hurdle":
        l=s*g1+se*rng.standard_normal(n)+sexeff*sx; T=np.quantile(l,pz); zero=l<T
    elif mech=="hard": zero=w<np.quantile(w,pz)
    else:
        z=(w-w.mean())/w.std(); a=brentq(lambda a:expit(a-1.5*z).mean()-pz,-30,30); zero=rng.random(n)<expit(a-1.5*z)
    y=np.where(zero,0,np.exp(m0+sd0*w)); X=np.c_[np.ones(n),sx]
    te=np.zeros(n,bool); te[rng.permutation(n)[:n//5]]=True; tr=~te; I=np.where(tr)[0]; P=I[~zero[I]]
    pred={};fx={};out={}
    def add(k,f,I_): pred[k]=G[np.ix_(te,I_)]@f[1]; fx[k]=X[te]@f[0]; out["h2_"+k]=f[2]/(f[2]+f[3]); return f
    yl=np.log(y+1); add("A_log1p",reml(yl[I],X[I],G[np.ix_(I,I)]),I)
    lw=np.where(zero,np.nan,(np.log(np.where(zero,1,y))-m0)/sd0); lo_=np.nanmin(lw[I]); ym=np.where(zero,lo_,lw)
    add("A_zero_at_min",reml(ym[I],X[I],G[np.ix_(I,I)]),I)
    fp=add("A_zero_missing",reml(lw[P],X[P],G[np.ix_(P,P)]),P)
    add("Full_data",reml(w[I],X[I],G[np.ix_(I,I)]),I)
    d,U=np.linalg.eigh(G[np.ix_(I,I)]); eig=(np.maximum(d,1e-6),U); zi=zero[I]
    # threshold: zero + quartiles of positives, cutpoints fixed at marginal normal quantiles
    qs=np.nanquantile(lw[I],[.25,.5,.75]); cat=np.where(zi,0,1+np.searchsorted(qs,np.where(zi,-9e9,lw[I])))
    p0=zi.mean(); cp=np.r_[-np.inf,norm.ppf(p0+(1-p0)*np.array([0,.25,.5,.75])),np.inf]
    add("B_threshold",gibbs(rng,cp[cat],cp[cat+1],X[I],eig,False),I)
    lwI=np.where(zi,0,lw[I]); 
    add("Tobit",gibbs(rng,np.where(zi,-np.inf,-9e9),np.where(zi,lo_,9e9),X[I],eig,False,~zi,lwI),I)
    fo=add("C_occurrence",gibbs(rng,np.where(zi,-np.inf,0.),np.where(zi,0.,np.inf),X[I],eig,True),I)
    tv=np.sqrt(1.)
    def EC(sexon): 
        return ndtr((fo[0][0]+pred["C_occurrence"]+sexon*fo[0][1]*sx[te])/tv)*np.exp(sd0*(fp[0][0]+pred["A_zero_missing"]+sexon*fp[0][1]*sx[te]))
    pred["C_hurdle"]=EC(0); Cfull=EC(1)
    if mech=="hurdle":
        t=lambda on: ndtr((s*g1[te]+on*sexeff*sx[te]-T)/se)*np.exp(sd0*(s*g2[te]+on*sexeff*sx[te]))
        targets={"merit":t(0),"g_occ":g1[te],"g_int":g2[te]}; Efull=t(1)
    else: targets={"merit":g2[te]}; Efull=None
    c=lambda a,b: float(np.corrcoef(a,b)[0,1])
    for k,v in pred.items():
        for tn,tv_ in targets.items(): out[f"{tn}|{k}"]=c(v,tv_)
    yt=w[te]; out["PA_raw_bv"]=c(pred["Full_data"],yt); out["PA_raw_bvsex"]=c(pred["Full_data"]+fx["Full_data"],yt); out["PA_adj_bv"]=c(pred["Full_data"],yt-sexeff*sx[te])
    if Efull is not None: out["C_with_sex_vs_Ey_with_sex"]=c(Cfull,Efull); out["A_bv_vs_Ey_with_sex"]=c(pred["A_log1p"],Efull)
    out.update(mech=mech,rg=rg,pz=pz,rep=rep,h2=h2); return out
if __name__=="__main__":
    from multiprocessing import Pool
    outf=sys.argv[1]; R=int(sys.argv[2])
    jobs=[(m,r,p,k,.3) for k in range(R) for m,r in (("hurdle",1.),("hurdle",.5),("hurdle",0.),("hard",1.),("soft",1.)) for p in (.1,.25,.5,.75)]
    with Pool(4) as po, open(outf,"w") as f:
        for o in po.imap_unordered(one,jobs): f.write(json.dumps(o)+"\n"); f.flush()
