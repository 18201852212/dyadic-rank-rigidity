"""Supplement to the originality review. Python 3.10+ and SymPy.
All tests compute the integer Smith form of the full physical matrix.
The general arguments are in the accompanying note.
"""
from itertools import permutations, product
from sympy import eye, zeros, ZZ
from sympy.matrices.normalforms import smith_normal_form


def rho(A, m):
    return sum(int(z) % m != 0 for z in smith_normal_form(A, domain=ZZ).diagonal())


def check(ok, context):
    if not ok:
        raise AssertionError(context)


def boundary(n, b):
    a, s = 2**b, 2*b+1
    t = 2**s
    Y = eye(n)
    if n == 5:
        q = 2*s
        Y[3,0] = -a**3
        Y[3,4] = Y[4,0] = t
    elif n == 4:
        q = 2*s+b
        Y[1,0] = Y[3,2] = t
        Y[3,0] = -a**3-2*a*a*t
    else:
        raise ValueError(n)
    counts = [0,0]
    tested = 0
    for v in permutations(range(n),4):
        for signs in product([-1,1],repeat=3):
            F = zeros(n)
            for i,j,c in zip(v,v[1:],signs):
                F[i,j] = c
            D = smith_normal_form(a*Y-F, domain=ZZ).diagonal()
            for u in (0,1):
                N = a*2**(q+u)
                ok = any(int(x) % N == 0 for x in D)
                counts[u] += int(ok)
                predicted = (u==0 and
                    ((n==4 and v==(0,1,2,3) and signs==(1,1,1)) or
                     (n==5 and v[0]==0 and v[-1]==3 and 4 not in v and
                      signs[0]*signs[1]*signs[2]==1)))
                check(ok==predicted, (n,b,v,signs,q+u,ok))
            tested += 1
    print('n', n, 'b', b, 'q', q, 'tested', tested, 'feasible q / q+1', counts)
    return tested


def collision():
    # Odd cycle with one unused vertex and aggregate -4.
    n = 7
    Y = eye(n)
    for i in range(n):
        Y[i,(i+1)%n] = 1
    for g, expected in (([-2,-2,-2,-2,2,2],7), ([-4,-2,1,1,1,-1],6)):
        F = zeros(n)
        for j,z in enumerate(g):
            F[n-1,j]=(-1)**j*z
        check(sum(g)==-4 and sum(x*x for x in g)==24, g)
        result = rho(2*Y-F,16)
        check(result==expected,(g,result))
        print('same support, aggregate, cost:',g,'rho',result)


if __name__ == '__main__':
    collision()
    total = sum(boundary(n,b) for n,b in product([4,5],range(2,7)))
    print('signed candidates', total, 'precision checks', 2*total)
    print('ALL PASS')
