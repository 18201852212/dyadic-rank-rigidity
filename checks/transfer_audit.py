"""Astra, 2026-12-30. Python 3.10+ and SymPy. All checks use exact integers."""
from itertools import permutations, product
from random import Random
from sympy import Matrix, ZZ, eye, zeros, diag
from sympy.matrices.normalforms import smith_normal_form

rng = Random(20261230)


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def reduce_mod(A, m):
    return A.applyfunc(lambda z: int(z) % m)


def invert(A, m):
    # All inverses here are taken on odd determinant matrices.
    return A.inv().applyfunc(lambda z: int(z.p)*pow(int(z.q), -1, m) % m)


def rho(A, m):
    return sum(int(z) % m != 0 for z in smith_normal_form(A, domain=ZZ).diagonal())


def schur(Y, F, a, M, S, A, B, T, R):
    H, J = S+A+B, A+B+T
    L, K = T+R, S+R
    U = (a*Y-F).extract(H, J)
    Q = reduce_mod(Y.extract(L,K)-a*Y.extract(L,J)*invert(U,M)*Y.extract(H,K),M)
    k = len(S)
    G = Q[:k,:k]
    if R:
        G -= Q[:k,k:]*invert(Q[k:,k:],M)*Q[k:,:k]
    return reduce_mod(G,M)


def test_paths():
    counts = [0,0,0]
    for b,k,extra in product([1,2,3], [1,2,3], [0,1,2]):
        a, n = 2**b, 4*k+extra
        for s in sorted({2*b+1, 3*b}):
            for q in sorted({2*b+1,3*b,s+b,s+b+1,s+2*b+2}):
                M = 2**q
                for mode in range(3):
                    v = rng.sample(range(n), n)
                    S,A,B,T,R = [v[j*k:(j+1)*k] for j in range(4)]+[v[4*k:]]
                    H,J = S+A+B,A+B+T
                    Y = Matrix(n,n,lambda i,j: rng.choice([-5,1,3]) if i==j
                               else 2**s*rng.randint(-3,3))
                    F = zeros(n)
                    for i,j in zip(H,J):
                        F[i,j] = rng.choice([-1,1])
                    args = (Y,F,a,M,S,A,B,T,R)
                    if mode:
                        # K_eff depends additively on Y[T,S].
                        G = schur(*args)
                        for i,j in product(range(k),repeat=2):
                            Y[T[i],S[j]] -= G[i,j]
                        if mode==2 and q>s:
                            Y[T[0],S[-1]] += 2**s
                    require(all(Y[i,j] % 2**s == 0 for i in range(n)
                                for j in range(n) if i!=j), 'outside target class')
                    G = schur(*args)
                    full = rho(a*Y-F,a*M)
                    require(full == n-k+rho(G,M), ('rho', b,k,s,q,extra,mode))
                    if mode==1:
                        require(full==n-k, 'forced success')
                    if mode==2 and q>s:
                        require(full==n-k+1, 'forced failure')
                    counts[0] += 1
                    counts[1] += int(q>s+b)
                    counts[2] += int(full==n-k)
                    if q<=s+b:
                        gam = [Y[i,i]*Y[j,j]*Y[l,l]*Y[t,t]*F[i,j]*F[j,l]*F[l,t]
                               for i,j,l,t in zip(S,A,B,T)]
                        require(G==reduce_mod(Y.extract(T,S)+a**3*diag(*gam),M),'simplified')
    print("path Schur tests / beyond shortcut / feasible:", *counts)


def odd_matrix(n):
    while True:
        Y = Matrix(n,n,lambda i,j: rng.randint(-4,4))
        if Y.det()%2:
            return Y


def test_compression():
    count = 0
    for n in range(2,8):
        for r in range(1,n+1):
            for b,q in [(1,1),(2,3),(2,7),(3,12)]:
                a,M = 2**b,2**q
                Y,U,V = odd_matrix(n),odd_matrix(n)[:,:r],odd_matrix(n)[:,:r]
                small = reduce_mod(a*eye(r)-V.T*invert(Y,M)*U,M)
                require(rho(a*Y-U*V.T,a*M)==n-r+rho(small,M),('compression',n,r,b,q))
                count += 1
    print("odd determinant low-rank compression tests:",count)


def boundaries():
    for b,k in product([1,2,3,4], [1,2,3]):
        a = 2**b
        Y,F = eye(3*k),zeros(3*k)
        for i in range(0,3*k,3):
            Y[i+2,i] = -a*a
            F[i,i+1]=F[i+1,i+2]=1
        require((a*Y-F).rank()==2*k, 'two-edge block')
    print("two-edge block tests:",12)
    total=0
    for b in (2,3,4,5):
        a = 2**b
        Y = eye(4)
        for j in range(3):
            Y[3,j]=a**3
        hits=[]
        for q in (4*b,4*b+1):
            ok=0
            for v in permutations(range(4)):
                for signs in product([-1,1],repeat=3):
                    F=zeros(4)
                    for i,j,s in zip(v,v[1:],signs):
                        F[i,j]=s
                    ok += int(rho(a*Y-F,a*2**q)==3)
                    total+=1
            hits.append(ok)
        require(hits==[24,0], ('endpoint cutoff',b,hits))
        print("b =",b,"feasible signed paths at q=4b,4b+1:",*hits)
    print("signed paths tested:",total)


if __name__=="__main__":
    boundaries()
    test_compression()
    test_paths()
    print("ALL PASS")
