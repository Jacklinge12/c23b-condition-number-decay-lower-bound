# Numerical checks of the random-sign feedback dilation (23b lower bound 5/23).
# For a Hadamard H of order m, delete the first k rows/columns, and form
#   M_T = D + C T (I - A T)^{-1} B   (blocks of H/sqrt(m), T = diag of signs)
# Checks: M_T orthogonal; first-order term s_ij = sum_l tau_l H[i,l] H[l,j] obeys
# |s_ij| <= sqrt(2k ln(4n^2)) for some sign vector; the entry bound
# ||M||_max <= (1 + max|s|/sqrt(m) + 2k^2/m)/sqrt(m); compare with T = I (AJM Lemma 4).
import numpy as np, sys
def sylvester(t):
    H=np.array([[1.0]])
    for _ in range(t): H=np.block([[H,H],[H,-H]])
    return H
def paley1(q):  # q prime, q = 3 mod 4 -> order q+1
    sq={(x*x)%q for x in range(1,q)}
    chi=np.array([0]+[1 if x in sq else -1 for x in range(1,q)],float)
    Q=np.array([[chi[(j-i)%q] for j in range(q)] for i in range(q)])
    S=np.zeros((q+1,q+1)); S[0,1:]=1; S[1:,0]=-1; S[1:,1:]=Q
    return S+np.eye(q+1)
def build(H,k,tau):
    m=H.shape[0]; U=H/np.sqrt(m); A=U[:k,:k]; B=U[:k,k:]; C=U[k:,:k]; D=U[k:,k:]
    T=np.diag(tau); X=np.linalg.solve(np.eye(k)-A@T,B)
    return D+C@T@X
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
mats=[('Sylvester',sylvester(11)),('Paley I q=2039',paley1(2039))]
print('%-16s %5s %4s %10s %8s %8s %8s %9s %9s %9s'%('H','m','k','orth.err','max|s|','Hoeff','AJMcase','u*sqrt(m)','bound','AJM 1/(1-k/sqrt m)'))
for name,H in mats:
    m=H.shape[0]; assert np.allclose(H@H.T,m*np.eye(m))
    for k in [4,8,16,32]:
        n=m-k; Hk=H; 
        for label,tau in [('T=I',np.ones(k))]+[('rand',None)]:
            if tau is None:   # best of 20 random sign vectors by max|s|
                P=Hk[k:,:k]; Q=Hk[:k,k:]; best=None
                for _ in range(20):
                    t=rng.choice([-1.0,1.0],k); s=np.abs((P*t)@Q).max()
                    if best is None or s<best[0]: best=(s,t)
                tau=best[1]
            M=build(Hk,k,tau); err=np.abs(M.T@M-np.eye(n)).max()
            s=np.abs((Hk[k:,:k]*tau)@Hk[:k,k:]).max(); hoef=np.sqrt(2*k*np.log(4*n*n))
            u=np.abs(M).max(); bound=1+s/np.sqrt(m)+2*k*k/m
            print('%-16s %5d %4d %10.2e %8.0f %8.1f %8s %9.5f %9.5f %9.5f'%(name,m,k,err,s,hoef,label,u*np.sqrt(m),bound,1/(1-k/np.sqrt(m))))
            assert err<1e-9 and u*np.sqrt(m)<=bound+1e-12
