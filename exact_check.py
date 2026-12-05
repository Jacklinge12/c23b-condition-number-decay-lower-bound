# Exact (integer) check of the feedback dilation for a Sylvester Hadamard matrix of square order
# m = s^2, so that H/sqrt(m) = H/s is rational.  With N = s*I - H_A T,
#   Z = det(N) H_D + H_C T adj(N) H_B   and   M = Z / (s det N).
# Check Z^T Z = (s det N)^2 I exactly, and the entry bound
#   max|M| <= (1 + max|s_ij|/s + 2k^2/m)/s   with s_ij = sum_l tau_l H[i,l] H[l,j].
import numpy as np, itertools, sys
from fractions import Fraction
def det_adj(N):
    # exact determinant and adjugate of a small integer matrix via Fraction Gauss-Jordan
    k=len(N); A=[[Fraction(int(N[i][j])) for j in range(k)]+[Fraction(int(i==j)) for j in range(k)] for i in range(k)]
    det=Fraction(1)
    for c in range(k):
        p=next(r for r in range(c,k) if A[r][c]!=0)
        if p!=c: A[c],A[p]=A[p],A[c]; det=-det
        det*=A[c][c]; piv=A[c][c]; A[c]=[x/piv for x in A[c]]
        for r in range(k):
            if r!=c and A[r][c]!=0:
                f=A[r][c]; A[r]=[a-f*b for a,b in zip(A[r],A[c])]
    inv=[row[k:] for row in A]; d=int(det); assert det.denominator==1
    adj=[[int(d*inv[i][j]) for j in range(k)] for i in range(k)]
    assert all((d*inv[i][j]).denominator==1 for i in range(k) for j in range(k))
    return d, np.array(adj,dtype=object)
def sylvester(t):
    H=np.array([[1]],dtype=object)
    for _ in range(t): H=np.block([[H,H],[H,-H]])
    return H
rng=np.random.default_rng(3)
for t,k in [(6,3),(8,4),(8,6),(10,8)]:
    H=sylvester(t); m=H.shape[0]; s=int(round(m**0.5)); assert s*s==m; n=m-k
    for trial,tau in enumerate([np.ones(k,int)]+[rng.choice([-1,1],k) for _ in range(3)]):
        T=np.diag(tau).astype(object)
        HA=H[:k,:k]; HB=H[:k,k:]; HC=H[k:,:k]; HD=H[k:,k:]
        N=(s*np.eye(k,dtype=int).astype(object)-HA.dot(T)).tolist()
        det,adj=det_adj(N)
        Z=det*HD+HC.dot(T).dot(adj).dot(HB)
        Zi=Z.astype(np.int64) if t<=8 else Z
        G=(Zi.T.dot(Zi)) if t<=8 else None
        if t<=8:
            ok=np.array_equal(G,np.diag(np.full(n,(s*det)**2,dtype=np.int64)))
        else:   # exact check on 40 random columns (full Gram is large)
            cols=rng.choice(n,40,replace=False); Gs=Z[:,cols].T.dot(Z); ok=all(Gs[a,c]==((s*det)**2 if c==cols[a] else 0) for a in range(40) for c in range(n))
        smax=int(np.abs((HC*tau).dot(HB)).max())
        umax=max(abs(int(z)) for z in Z.flat)   # max|M| = umax/(s|det|)
        lhs=umax*m*m                          # compare umax/(s|det|) <= (m*s + smax*m/... ) exactly:
        # bound: (1 + smax/s + 2k^2/m)/s ; multiply both sides by s*|det|*m*s
        rhs=abs(det)*(m*s+smax*m+2*k*k*s)
        print('m=%5d k=%d %s exact orthogonal=%s  max|s|=%d  u*sqrt(m)=%.6f  bound=%.6f  holds=%s'%(m,k,'T=I ' if trial==0 else 'rand',ok,smax,umax/abs(det),1+smax/s+2*k*k/m, umax*m*s<=rhs*1))
        assert ok and umax*m*s<=rhs
