"""Finite exact cross-checks for the nonidentity dyadic transfer theorem.
Run with Python 3 and sympy. These tests are not the general proof."""
import itertools as it
import random
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
rng=random.Random(20261230)

def rho(A,m):
    """Number of nonzero Smith entries modulo a power of two."""
    A=[[x%m for x in r] for r in A]
    ans=0
    while A and A[0] and m>1:
        p=next(((i,j) for i,r in enumerate(A) for j,v in enumerate(r) if v%2),None)
        if p is None:
            A=[[x//2 for x in r] for r in A]; m//=2
            continue
        i,j=p
        A[0],A[i]=A[i],A[0]
        for r in A:r[0],r[j]=r[j],r[0]
        inv=pow(A[0][0],-1,m)
        A=[[(r[c]-r[0]*inv*A[0][c])%m for c in range(1,len(r))] for r in A[1:]]
        ans+=1
    return ans

def exact(A,m):
    S=smith_normal_form(Matrix(A),domain=ZZ)
    return sum(int(S[i,i])%m!=0 for i in range(min(S.shape)))

def pert(Y,a,F):
    A=[[a*x for x in r] for r in Y]
    for i,j,sgn in F:A[i][j]-=sgn
    return A

def path_data(F,n,k):
    nxt={i:(j,s) for i,j,s in F}
    if len(nxt)!=3*k or len({j for i,j,s in F})!=3*k:return None
    starts=set(nxt)-{j for i,j,s in F}
    seen=set(); chains=[]
    for i in sorted(starts):
        vertices=[i];sg=1
        for _ in range(3):
            if vertices[-1] not in nxt:return None
            j,s=nxt[vertices[-1]];vertices.append(j);sg*=s
        if vertices[-1] in nxt or len(set(vertices))!=4 or seen.intersection(vertices):return None
        seen.update(vertices);chains.append((vertices,sg))
    return chains if len(chains)==k else None

def pred(Y,a,M,F,k):
    n=len(Y); chains=path_data(F,n,k)
    if chains is None:return False
    for i,(V,sg) in enumerate(chains):
        product=sg
        for v in V:product*=Y[v][v]
        for j,(W,_) in enumerate(chains):
            if (Y[V[-1]][W[0]]+(a**3*product if i==j else 0))%M:return False
    return True

def near(n,s,density=True):
    return [[rng.choice([-9,-3,1,5,17]) if i==j else (2**s*rng.randint(-3,3) if density else 0) for j in range(n)] for i in range(n)]

def chain_F(n,k):
    v=rng.sample(range(n),4*k)
    return [(v[4*i+j],v[4*i+j+1],rng.choice([-1,1])) for i in range(k) for j in range(3)]

# Exhaust every F of cost at most 3 on eleven four-by-four matrices.
cases=[]
for b,q in [(1,3),(1,4),(2,5),(2,6),(2,7)]:
    s=2*b+1
    cases.append((b,q,near(4,s,False)))
    cases.append((b,q,near(4,s)))
# Deliberate high-precision cancellation, at q=7 (a=4).
Y=[[int(i==j) for j in range(4)] for i in range(4)]
Y[3][0]=-4**3
cases.append((2,7,Y))
count=snfcount=0
for b,q,Y in cases:
    a=2**b;M=2**q;N=a*M;m=0
    for t in range(4):
        for pos in it.combinations(range(16),t):
            for signs in it.product([-1,1],repeat=t):
                F=[(p//4,p%4,sg) for p,sg in zip(pos,signs)]
                A=pert(Y,a,F); ok=rho(A,N)<=3
                expected=t==3 and pred(Y,a,M,F,1)
                assert ok==expected,(b,q,Y,F,ok,expected)
                if (t==3 and path_data(F,4,1) is not None) or t<=1:
                    assert rho(A,N)==exact(A,N)
                    snfcount+=1
                count+=1;m+=ok
    print('exhaustive',b,q,'cost<=3 successes',m,flush=True)
print('exhaustive checks',count,'independent integer SNF',snfcount,flush=True)
# k=2,3 and spare vertices. Compare formula against actual integer SNF.
nchecks=0
for b,q in [(1,3),(1,4),(2,5),(2,6),(2,7),(3,7),(3,9),(3,10)]:
    a=2**b;M=2**q;N=a*M;s=2*b+1
    for k in (2,3):
        for trial in range(48):
            n=4*k+trial%3
            Y=near(n,s)
            F=chain_F(n,k);chains=path_data(F,n,k)
            if trial%3==0:
                # Ensure condition is met, including high-precision diagonal cancellation.
                for i,(V,sg) in enumerate(chains):
                    d=sg
                    for v in V:d*=Y[v][v]
                    for j,(W,_) in enumerate(chains):
                        Y[V[-1]][W[0]]=(-a**3*d if i==j else 0)+M*rng.randint(-2,2)
            elif trial%3==1:
                # Force off-diagonal obstruction whenever q>s.
                V,_=chains[0]; W,_=chains[1]
                Y[V[-1]][W[0]]=2**s
            A=pert(Y,a,F); expected=pred(Y,a,M,F,k)
            assert (exact(A,N)<=n-k)==expected,(b,q,k,Y,F)
            assert exact(A,N)==rho(A,N)
            nchecks+=1
print('k=2,3 chain checks: exact integer SNF',nchecks,flush=True)
# Generic odd-determinant single-error characterization.
rank1tests=0
for n in (2,3,4,5):
    for trial in range(15):
        Y=near(n,1) if trial%2 else [[rng.randint(-5,5) for j in range(n)] for i in range(n)]
        YY=Matrix(Y);det=int(YY.det())
        if det%2==0:continue
        adj=YY.adjugate()
        for b,q in [(1,3),(2,6),(3,9)]:
            a=2**b;M=2**q;N=a*M
            for i,j,sg in it.product(range(n),range(n),(-1,1)):
                expected=(sg*int(adj[j,i])-a*det)%M==0
                A=pert(Y,a,[(i,j,sg)])
                assert (exact(A,N)<=n-1)==expected,(Y,b,q,i,j,sg)
                rank1tests+=1
print('generic rank-one exact integer SNF checks',rank1tests,flush=True)
