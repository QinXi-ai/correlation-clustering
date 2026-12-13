"""Exact Bernstein certificates for the three-sample pivot.

The polynomial arithmetic uses SymPy over QQ.  The subdivision itself uses
only integers. Coordinates of a vertex are TWICE (a,b,c,t).
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial, prod, lcm
from sympy.polys.rings import ring
from sympy.polys.domains import QQ


def weights(x):
    # Third coordinate is sqrt(12) times the actual weight.
    return ((1+x)*(1-3*x/4+x**2*(-137+282*x-160*x**2)/200)/2,
            x*(540+53*x)/1000,
            1+x/4)


def residual(y, t, negative):
    x = [2*a-1 for a in y]
    m = [a*a*(3-2*a) for a in y]
    h = [weights(a) for a in x]
    r = 0
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        c = 4*(t-y[j]*y[k])
        u,v = x[j],x[k]
        joint = m[j]*m[k] + (3*(1-u*u)*(1-v*v)*c + 3*u*v*c*c + c**3)/16
        decided = m[j]+m[k]-joint
        if i in negative:
            r += 4*y[i]*decided/3 - joint
        else:
            r += 4*(1-y[i])*decided/3 - (decided-joint)
        r -= (h[j][0]*h[k][0]*c + h[j][1]*h[k][1]*c**2
              + h[j][2]*h[k][2]*c**3/12)
    return r


def powers(size, total):
    if size == 1:
        yield (total,)
    else:
        for i in range(total+1):
            for rest in powers(size-1,total-i):
                yield (i,) + rest


@lru_cache(None)
def indices(size, degree):
    return tuple(powers(size,degree))


def coefficients(vertices, negative):
    n = len(vertices)
    R,*z = ring(','.join(f'z{i}' for i in range(n)),QQ)
    linear = [sum(a*b for a,b in zip(row,z))/2 for row in zip(*vertices)]
    p = residual(linear[:3],linear[3],negative)
    degree = max(map(sum,p))
    t = sum(z)
    terms = [R.zero for _ in range(degree+1)]
    for mon,val in p.items():
        terms[sum(mon)][mon] = val
    poly = sum(q*t**(degree-d) for d,q in enumerate(terms))
    denominator = lcm(*(int(x.denominator) for x in poly.values()))
    out = []
    for k in indices(n,degree):
        a = poly.get(k,QQ.zero)*denominator
        assert a.denominator == 1
        out.append(int(a.numerator)*prod(factorial(i) for i in k))
    return degree,out


@lru_cache(None)
def lines(n, degree, i, j):
    # Each line starts at the endpoint with all i+j slots at i.
    ind = indices(n,degree)
    pos = {k:q for q,k in enumerate(ind)}
    out = []
    for a in ind:
        if a[j]:
            continue
        b = list(a)
        line = []
        for k in range(a[i]+1):
            b[i],b[j] = a[i]-k,k
            line.append(pos[tuple(b)])
        out.append(tuple(line))
    return out


def bisect(c,n,degree,i,j,r=F(1,2)):
    # At each step omit the division by q. Restore the common scale
    # q^degree on all lines, including those shorter than degree.
    p,q = r.numerator,r.denominator
    if not 0 < p < q or not 0 <= i < j < n:
        raise ValueError((i,j,n,r))
    left,right = [0]*len(c),[0]*len(c)
    scales = [q**(degree-k) for k in range(degree+1)]
    for line in lines(n,degree,i,j):
        work = [c[k] for k in line]
        for k in range(len(line)):
            left[line[k]] = work[0] * scales[k]
            right[line[-k-1]] = work[-1] * scales[k]
            work = [(q-p)*a+p*b for a,b in zip(work,work[1:])]
    return left,right


def verify(vertices,negative=(),maxdepth=60,tree=None):
    d,start = coefficients(vertices,negative)
    n = len(vertices)
    K = indices(n,d)
    corners = [K.index(tuple(d*int(i==j) for j in range(n))) for i in range(n)]
    leaves,depth = 0,0
    stack = [(0,start,tuple(tuple(F(v) for v in row) for row in vertices))]
    while stack:
        h,c,v = stack.pop()
        val = min(c)
        if val>=0:
            if tree is not None:
                tree.append(None)
            leaves += 1
            depth = max(depth,h)
            continue
        bad = K[c.index(val)]
        if h>=maxdepth or any(c[q]<0 for q in corners):
            raise ArithmeticError((h,leaves,bad,[[float(a/2) for a in x] for x in v],val/max(map(abs,c))))
        active = [i for i in range(n) if bad[i]]
        ratio = F(1,2)
        origin = [sum(vv[:3])-3 for vv in v]
        crossing = [(i,j) for i,j in combinations(range(n),2) if origin[i]*origin[j]<0]
        if h == 0 and n==5:
            i,j = 0,4
        elif n==5 and v[1]==(0,0,2,0) and v[4]==(2,2,2,2) and h==1:
            i,j = 1,4
        elif n==5 and crossing:
            i,j = crossing[0]
            ratio = origin[i]/(origin[i]-origin[j])
        else:
            i,j = max(combinations(active,2),key=lambda ij:sum(
                (v[ij[0]][q]-v[ij[1]][q])**2 for q in range(4)))
        if tree is not None:
            tree.append([i,j,ratio.numerator,ratio.denominator])
        mid = tuple((1-ratio)*a+ratio*b for a,b in zip(v[i],v[j]))
        left,right = bisect(c,n,d,i,j,ratio)
        stack.append((h+1,right,v[:i]+(mid,)+v[i+1:]))
        stack.append((h+1,left,v[:j]+(mid,)+v[j+1:]))
    print(f'{n} vertices, negative={negative}, degree={d}, '
          f'coefficients={len(K)}, leaves={leaves}, depth={depth}')
    return leaves, depth


if __name__ == '__main__':
    import argparse
    import json
    from pathlib import Path
    args = argparse.ArgumentParser()
    args.add_argument('--tree',type=Path,help='write subdivision choices for independent audit')
    target = args.parse_args().tree
    O,U,D,H,I = (0,0,0,0),(0,0,2,0),(0,1,1,0),(1,1,1,0),(2,2,2,2)
    trees = [[],[]]
    verify([O,U,D],(0,),tree=trees[0])
    verify([O,U,D,H,I],tree=trees[1])
    if target:
        target.write_text(json.dumps(trees,separators=(',',':'))+'\n',encoding='ascii')
