"""Ajuste espectral com teto de herdabilidade.
u2_k = (1+c)*(1+theta*(m_k-1)) + N*sum_cl tau_cl*T_k,cl/n_k ; tau>=0 ; sum tau_cl*M_cl <= H."""
import numpy as np
from scipy.optimize import nnls
THETAS=np.arange(0,1.61,.05)
def grupos(nb,G=100): return np.floor(np.arange(nb)*G/nb).astype(int)
def dados(lst,ok): return tuple(np.concatenate([x[k][ok] for x in lst],1) for k in range(4))
def resumo(n,u,m,T,G=100):
    g=grupos(len(n),G); S=lambda a:np.stack([a[g==i].sum(0) for i in range(G)]); return S(n),S(u),S(m),S(T)
def media(n,u,m,T): return u/n,m/n,T/n[:,None]
def ajusta(tot,W,N,mcl,H,c=None,thetas=THETAS):
    """c=None: livre e >=0; c=numero: fixo. Devolve (chi2,theta,c,tau)."""
    r,M,F=tot; best=None; use=mcl>0; h=mcl[use]
    for t in thetas:
        mt=1+t*(M-1); G=N*F[:,use]/h                       # coluna por unidade de h2 na classe
        y=r-mt*(1+(0 if c is None else c)); A=W@G; y=W@y; P=1e4
        cols=[A,np.zeros((len(y),1))]; soma=np.r_[np.ones(A.shape[1]),1.]/max(H,1e-6)
        if c is None: cols=[(W@mt)[:,None]]+cols; soma=np.r_[0,soma]
        x,_=nnls(np.vstack([np.concatenate(cols,1),P*soma]),np.r_[y,P],maxiter=5000)
        x1=x[:-1]; q=((np.concatenate(cols,1)[:,:-1]@x1-y)**2).sum()
        if best is None or q<best[0]: best=(q,t,x1[0] if c is None else c,x1[1:] if c is None else x1)
    return best
def pesos(S,piso=.003):
    tot=[a.sum(0) for a in S]; J=np.array([media(*[t-a[i] for t,a in zip(tot,S)])[0] for i in range(len(S[0]))]); G=len(J)
    C=np.cov(J.T,ddof=0)*(G-1)+np.eye(J.shape[1])*piso**2; return media(*tot),C,np.linalg.cholesky(np.linalg.inv(C)).T
def perfil(S,N,mcl,Hs=(0.,.1,.26,.37,.5,.75,1.,1.5,2.68,5.,10.),c0=None,piso=.003):
    tot,C,W=pesos(S,piso); out=[]
    for H in Hs:
        a=ajusta(tot,W,N,mcl,H); b=ajusta(tot,W,N,mcl,H,c=0.); out.append(dict(H=H,c=a[2],h2=a[3].sum(),theta=a[1],chi2=a[0],chi2_c0=b[0],theta_c0=b[1],h2_c0=b[3].sum()))
    return tot,C,out
def jack_c(S,N,mcl,H,piso=.003,thetas=THETAS):
    tot,C,W=pesos(S,piso); c=ajusta(tot,W,N,mcl,H,thetas=thetas); T=[a.sum(0) for a in S]; G=len(S[0]); th=np.clip(c[1]+np.arange(-.15,.16,.05),0,None) if len(thetas)>1 else thetas
    v=np.array([(lambda b:(b[2],b[3].sum()))(ajusta(media(*[t-a[i] for t,a in zip(T,S)]),W,N,mcl,H,thetas=th)) for i in range(G)]); return (c[2],c[3].sum()),np.sqrt(v.var(0)*(G-1))
def h2_minimo(S,N,mcl,folga=3.84,piso=.003,Hmax=20,thetas=THETAS):
    """menor h2 total com que c=0 não ajusta pior que o melhor ajuste livre por mais que `folga`."""
    tot,C,W=pesos(S,piso); f=lambda H,c:ajusta(tot,W,N,mcl,H,c=c,thetas=thetas)[0]; ref=f(Hmax,None)
    if f(Hmax,0.)-ref>folga: return np.inf
    lo,hi=0.,Hmax
    if f(0.,0.)-ref<=folga: return 0.
    for _ in range(12): 
        mid=(lo+hi)/2; lo,hi=(lo,mid) if f(mid,0.)-ref<=folga else (mid,hi)
    return hi
