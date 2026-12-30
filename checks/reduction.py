"""Finite exact cross-checks for unit-elimination compression,
weighted-path congruences, and physical cycle patterns. Python 3 + SymPy."""
import random
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
rng=random.Random(20261230)

def rho(A,m):
    if not A.rows or not A.cols:return 0
    S=smith_normal_form(A,domain=ZZ)
    return sum(int(S[i,i])%m!=0 for i in range(min(S.shape)))

def zmat(m,n):return Matrix.zeros(m,n)

def red(A,m,units_only=False):
    """P A Q mod m, with row/column transforms P,Q.
    Odd pivots only if units_only, otherwise valuation-ordered diagonalization."""
    A=A.applyfunc(lambda x:int(x)%m)
    nr,nc=A.shape
    P=Matrix.eye(nr); Q=Matrix.eye(nc)
    j=0
    while j<min(nr,nc):
        opts=[(int(A[u,v]) & -int(A[u,v]),u,v)
              for u in range(j,nr) for v in range(j,nc) if A[u,v]]
        if not opts:break
        g,u,v=min(opts)
        if units_only and g!=1:break
        A.row_swap(j,u);P.row_swap(j,u)
        A.col_swap(j,v);Q.col_swap(j,v)
        fac=pow(int(A[j,j])//g,-1,m)
        A[j,:]=(fac*A[j,:]).applyfunc(lambda x:int(x)%m)
        P[j,:]=(fac*P[j,:]).applyfunc(lambda x:int(x)%m)
        assert A[j,j]==g
        for u in range(j+1,nr):
            assert int(A[u,j])%g==0
            c=int(A[u,j])//g
            A[u,:]=(A[u,:]-c*A[j,:]).applyfunc(lambda x:int(x)%m)
            P[u,:]=(P[u,:]-c*P[j,:]).applyfunc(lambda x:int(x)%m)
        for v in range(j+1,nc):
            assert int(A[j,v])%g==0
            c=int(A[j,v])//g
            A[:,v]=(A[:,v]-c*A[:,j]).applyfunc(lambda x:int(x)%m)
            Q[:,v]=(Q[:,v]-c*Q[:,j]).applyfunc(lambda x:int(x)%m)
        j+=1
    return A,P,Q,j

def absorb(A,G,a,M):
    """A z in M im(G mod a) mod aM iff result*z=0 mod aM."""
    D,U,V,h=red(G,a)
    assert (U*G*V-D).applyfunc(lambda x:int(x)%a)==zmat(*G.shape)
    lam=[a//int(D[i,i]) if i<h else 1 for i in range(A.rows)]
    return (Matrix.diag(*lam)*U*A).applyfunc(lambda x:int(x)%(a*M))

def compress(Y,F,a,M):
    n=Y.rows;N=a*M
    I=[i for i in range(n) if any(F[i,j] for j in range(n))]
    O=[i for i in range(n) if i not in I]
    C=Y.extract(O,range(n))
    W,P,Q,m=red(C,N,True)
    assert (P*C*Q-W).applyfunc(lambda x:int(x)%N)==zmat(*C.shape)
    assert W[:m,:]==Matrix.eye(m).row_join(zmat(m,n-m))
    assert W[m:,:m]==zmat(C.rows-m,m)
    A=(a*Y.extract(I,range(n))-F.extract(I,range(n)))*Q[:,m:]
    G=F.extract(I,range(n))*Q[:,:m]
    K=absorb(A,G,a,M).col_join(a*W[m:,m:])
    d=n-red(Y,2,True)[3]
    assert K.rows==K.cols==n-m and K.rows<=len(I)+d
    return m,K

def cycle(n):
    Y=Matrix.eye(n)
    for i in range(n):Y[i,(i+1)%n]+=1
    return Y

checks=0
for n in range(2,11):
    for trial in range(64):
        if trial%8==0:Y=cycle(n)
        elif trial%8==1:Y=zmat(n,n)
        elif trial%8==2:Y=Matrix.eye(n)
        elif trial%8==3:Y=Matrix.diag(*[2**rng.randrange(4) for _ in range(n)])
        elif trial%8==4:Y=Matrix(n,n,lambda i,j:2*rng.randint(-4,4))
        elif trial%8==5:
            Y=Matrix(n,n,lambda i,j:rng.randint(-4,4));Y[n-1,:]=Y[0,:]
        else:Y=Matrix(n,n,lambda i,j:rng.randint(-6,6))
        a=2**rng.randrange(1,5);M=2**rng.randrange(1,10)
        F=zmat(n,n)
        I=rng.sample(range(n),rng.randrange(n+1))
        for i in I:
            for j in rng.sample(range(n),rng.randrange(1,n+1)):
                F[i,j]=rng.choice([-4,-2,-1,1,2,4])
        m,K=compress(Y,F,a,M)
        assert rho(a*Y-F,a*M)==m+rho(K,a*M),(Y,F,a,M)
        checks+=1
print('general exact integer Smith checks',checks,flush=True)

def chain(N,k):
    perm=rng.sample(range(N),4*k)
    V=[perm[4*i:4*i+4] for i in range(k)]
    sig=[[rng.choice([-1,1]) for _ in range(3)] for i in range(k)]
    F=zmat(N,N)
    for v,e in zip(V,sig):
        for j in range(3):F[v[j],v[j+1]]=e[j]
    return V,sig,F

def wpath(D,V,sig,a):
    n=D.rows;k=len(V);W=zmat(k,n);X=zmat(n,k);Gamma=zmat(k,k)
    for i,(v,e) in enumerate(zip(V,sig)):
        S,A,B,T=v;alpha,beta,delta=e
        d0,d1,d2,d3=[D[j,j] for j in v]
        X[S,i]=1;X[A,i]=alpha*a*d0;X[B,i]=alpha*beta*a*a*d0*d1
        X[T,i]=alpha*beta*delta*a**3*d0*d1*d2
        W[i,T]=1;W[i,B]=delta*a*d3;W[i,A]=delta*beta*a*a*d2*d3
        W[i,S]=delta*beta*alpha*a**3*d1*d2*d3
        Gamma[i,i]=alpha*beta*delta*d0*d1*d2*d3
    return W,X,Gamma

# Exact modular Schur calculation for row-rescaled matrix
def effective(Y,F,V,a,M):
    n=Y.rows
    H=[v[j] for j in range(3) for v in V]
    J=[v[j] for j in range(1,4) for v in V]
    T=[v[3] for v in V];S=[v[0] for v in V]
    R=[i for i in range(n) if i not in H+T]
    rows=H+R+T;cols=J+R+S
    Z=(a*Y-F).extract(rows,cols)
    for i in range(len(H),n):Z[i,:]=Z[i,:].applyfunc(lambda x:int(x)//a)
    m=n-len(V)
    A=Z[:m,:m]; B=Z[:m,m:];C=Z[m:,:m];D=Z[m:,m:]
    Ai=A.inv_mod(M)
    return (D-C*Ai*B).applyfunc(lambda x:int(x)%M)

checks=passct=0
for b in (1,2,3):
    a=2**b
    for s in (2*b+1,3*b,3*b+1):
        for k in (1,2,3):
            for trial in range(32):
                n=4*k+trial%3
                q=rng.randrange(2*b+1,2*s+(b if n==4*k else 0)+1)
                M=2**q
                D=Matrix.diag(*[rng.choice([-5,-1,1,3,7]) for _ in range(n)])
                V,e,F=chain(n,k);W,X,Gamma=wpath(D,V,e,a)
                E=Matrix(n,n,lambda i,j:0 if i==j else rng.randint(-3,3)*2**s)
                L=a**3*Gamma+W*E*X
                if trial%2==0 and all(int(v)%min(M,2**s)==0 for v in L):
                    for i,vi in enumerate(V):
                        for j,vj in enumerate(V):
                            E[vi[3],vj[0]]-=L[i,j]
                    # If q<s and L only divisible M, need correction a multiple of 2^s.
                    # Here L already divisible 2^s if q>=s; for q<s no correction needed.
                    if any(int(v)%2**s for v in E):
                        E=Matrix(n,n,lambda i,j:0 if i==j else 2**s*rng.randint(-3,3))
                Y=D+E
                P=(a**3*Gamma+W*E*X).applyfunc(lambda x:int(x)%M)
                K=effective(Y,F,V,a,M)
                assert P==K,(b,s,q,k,Y,F,P,K)
                ok=not any(P)
                assert (rho(a*Y-F,a*M)<=n-k)==ok
                checks+=1;passct+=ok
print('weighted-path exact Schur and integer Smith checks',checks,'feasible',passct,flush=True)

# Sharpness for fixed candidate when spare vertex is present.
for b in (1,2,3,4):
    a=2**b;s=3*b
    D=Matrix.eye(5);Y=D.copy();Y[3,0]=-a**3;Y[3,4]=Y[4,0]=2**s
    V=[[0,1,2,3]];sg=[[1,1,1]]
    F=zmat(5,5)
    for i in range(3):F[i,i+1]=1
    W,X,G=wpath(D,V,sg,a)
    M=2**(2*s+1)
    assert not any((a**3*G+W*(Y-D)*X).applyfunc(lambda x:int(x)%M))
    assert int(effective(Y,F,V,a,M)[0,0])==2**(2*s)
    assert rho(a*Y-F,a*M)==5
print('first-order boundary checks 4',flush=True)

def physical(r,g,assign,lengths):
    """g list of signed r-vectors, one per distinct physical column."""
    n=sum(lengths);F=zmat(n,n);beta=[];eta=[];paths=[];last=[]
    alpha=1;start=0
    for l in lengths:
        p=list(range(start,start+l));paths.append(p)
        eta.extend([alpha*(-1)**h for h in range(l)])
        beta.append(eta[-1]);last.append(p[-1])
        alpha=-beta[-1];start+=l
    used=[0]*r
    for v,t in zip(g,assign):
        j=paths[t][used[t]];used[t]+=1
        for i in range(r):F[last[i],j]=beta[i]*eta[j]*v[i]
    return cycle(n),F

def pattern_rank(r,g,assign,n,a,M):
    G=Matrix.hstack(*[Matrix(v) for v in g])
    B=zmat(r,r)
    for v,t in zip(g,assign):B[:,t]+=Matrix(v)
    C=Matrix.eye(r)
    for i in range(r-1):C[i,i+1]-=1
    C[r-1,0]-=(-1)**n
    K=absorb(a*C-B,G,a,M)
    return n-r+rho(K,a*M)

checks=0
for r in range(1,7):
    for trial in range(80):
        c=rng.randrange(1,7)
        g=[[rng.choice([0,0,0,-2,-1,1,2]) for _ in range(r)] for j in range(c)]
        for v in g:
            if not any(v):v[rng.randrange(r)]=1
        for i in range(r):
            if all(not v[i] for v in g):g[rng.randrange(c)][i]=1
        assign=[rng.randrange(r) for _ in g]
        lengths=[max(1,assign.count(i)) for i in range(r)]
        # n>=2 to avoid degenerate cycle.
        if sum(lengths)<2:lengths[0]+=1
        a=2**rng.randrange(1,4);M=2**rng.randrange(1,9)
        for extra in (0,1,2):
            lens=lengths[:];lens[rng.randrange(r)]+=extra
            n=sum(lens);Y,F=physical(r,g,assign,lens)
            assert sum(int(x)**2 for x in F)==sum(x*x for v in g for x in v)
            assert rho(a*Y-F,a*M)==pattern_rank(r,g,assign,n,a,M)
            # independent general reduction
            if extra==0:
                m,K=compress(Y,F,a,M)
                assert K.rows==r and rho(a*Y-F,a*M)==m+rho(K,a*M)
            checks+=1
print('physical cycle pattern integer Smith checks',checks,flush=True)

# Same aggregate and same cost, but different high bits: odd cycle n=9.
g1=[[-2],[-2]]
g2=[[-1]]*6+[[1]]*2
for g,good in ((g1,False),(g2,True)):
    Y,F=physical(1,g,[0]*len(g),[9])
    assert sum(int(x)**2 for x in F)==8 and sum(v[0] for v in g)==-4
    assert (rho(2*Y-F,16)<=8)==good
print('equal-cost/equal-aggregate obstruction verified',flush=True)
