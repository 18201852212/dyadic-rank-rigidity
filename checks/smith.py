"""Small independent Smith checks. Requires SymPy. Run from any directory."""
from itertools import product
from sympy import Matrix, ZZ, eye, zeros
from sympy.matrices.normalforms import smith_normal_form


def corank(A, modulus):
    diagonal = smith_normal_form(A, domain=ZZ).diagonal()
    return sum(int(d) % modulus == 0 for d in diagonal)


def check(condition, info):
    if not condition:
        raise AssertionError(info)


def terminals():
    tested = 0
    for b, q in [(1, 3), (2, 5), (2, 6), (2, 7)]:
        a, N = 2**b, 2**(b + q)
        for split, signs in product([0, 1], product([-1, 1], repeat=6)):
            A = a*eye(7+split)
            arcs = [(0, 1), (1, 2), (2, 6), (3, 4), (4, 5), (5, 6+split)]
            for arc, s in zip(arcs, signs):
                A[arc] -= s
            d = corank(A, N)
            check(d == (1+split if q <= 3*b else 0), (b, q, split, signs, d))
            tested += 1
    print("identity terminal tests:", tested)


def cycle(n, b, q):
    # Sections 6 and 7. Each occurrence of a target uses a fresh vertex.
    a, N = 2**b, 2**(b+q)
    seven = n % 2 and q >= 2*b+2
    if seven:
        lengths, targets, signs = [2,1,1,2,1,1,1], [0,1,4,5,0,3,3], '------+'
    else:
        lengths, targets = [2,1,2,1,2,1], [0,4,0,4,2,2]
        signs = '++++-+' if q == 2*b+1 else '+--+-+'
    lengths[-1] += n-sum(lengths)
    unused = [sum(lengths[:i]) for i in range(len(lengths))]
    Y, F = eye(n), zeros(n)
    for i in range(n):
        Y[i,(i+1) % n] = 1
    for i,(j,sign) in enumerate(zip(targets, signs)):
        r, s = sum(lengths[:i+1])-1, unused[j]
        check(s < sum(lengths[:j+1]), (n, i, j))
        unused[j] += 1
        F[r,s] = (-1)**(r+s)*(1 if sign == '+' else -1)
    check(sum(v*v for v in F) == (7 if seven else 6), (n,b,q))
    check(corank(a*Y-F, N) >= 2, (n,b,q,signs))


if __name__ == '__main__':
    terminals()
    cases = [(n,b,q) for n in range(9,15) for b in range(2,6)
             for q in range(2*b+1,3*b+1)]
    for case in cases:
        cycle(*case)
    print("cycle upper bounds:", len(cases))
    print("ALL PASS")
