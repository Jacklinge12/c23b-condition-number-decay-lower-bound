# First-order term of the dilation at order m = 8192: s_ij = sum_l tau_l H[i,l] H[l,j]
# (i, j kept, l deleted).  T = I (AJM's choice) versus the best of a few random sign vectors.
import numpy as np, sys
def sylvester(t):
    H=np.array([[1]],np.int8)
    for _ in range(t): H=np.block([[H,H],[H,-H]])
    return H
def paley1(q):
    x=np.arange(q); sq=np.zeros(q,bool); sq[(x[1:]*x[1:])%q]=True
    chi=np.where(sq,1,-1).astype(np.int8); chi[0]=0
    Q=chi[(x[None,:]-x[:,None])%q]
    S=np.zeros((q+1,q+1),np.int8); S[0,1:]=1; S[1:,0]=-1; S[1:,1:]=Q
    return S+np.eye(q+1,dtype=np.int8)
def maxs(P,Q,tau):
    best=0
    for a in range(0,P.shape[0],1024):
        best=max(best,np.abs((P[a:a+1024]*tau)@Q).max())
    return best
rng=np.random.default_rng(7)
for name,H in [('Sylvester 8192',sylvester(13)),('Paley I q=8191',paley1(8191))]:
    m=H.shape[0]; Hf=H.astype(np.float32)
    # orthogonality spot check on random rows
    r=rng.choice(m,50,replace=False); G=Hf[r]@Hf.T; assert np.all(G[np.arange(50),r]==m) and np.count_nonzero(G)==50
    for k in [16,32,45,64,90]:
        n=m-k; P=Hf[k:,:k]; Q=Hf[:k,k:]
        sI=maxs(P,Q,np.ones(k,np.float32))
        sr=min(maxs(P,Q,rng.choice([-1,1],k).astype(np.float32)) for _ in range(4))
        print('%-15s k=%3d  T=I: max|s|=%3d   random signs (best of 4): %3d   Hoeffding sqrt(2k ln 4n^2)=%.1f'%(name,k,sI,sr,np.sqrt(2*k*np.log(4*n*n))),flush=True)
