"""Audit the exact geometry and spot-check the prefix polynomial expansion.

The continuum proof is in a2_optex_positive.py. This companion uses a
separate volume integral, integer separating planes, and direct enumeration
of the trial probabilities. The point checks alone cannot prove the theorem.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial, comb

def log_coefficients():
    z = Q(31, 231)
    low = 4 * sum(z**(2*i+1) / (2*i+1) for i in range(8))
    high = low + 4 * z**17 / (17*(1-z*z))
    coeff = []
    for i in range(1, 8):
        c, d = (u**i * 10**9 // factorial(i) for u in (low, high))
        assert c == d
        coeff.append(Q(c, 10**9))
    return coeff

def evalpoly(x, p):
    return sum(y*x**i for i, y in enumerate(p))

def mul(p, q):
    a = [Q(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            a[i+j] += x*y
    return a

def budgets():
    c = log_coefficients()
    p = [sum(c[i]*comb(i,k)*2**(i-k)*(-1)**k for i in range(k,7))
         for k in range(7)]
    neg = mul([0, Q(5,3), Q(-4,3)], p)
    neg[1] += Q(4,3)
    p[0] += (Q(131,100)**3-1)*Q(2,3) - evalpoly(Q(3,2), c)
    pos = mul([Q(2,3), -2, Q(4,3)], p)
    pos[0] += Q(4,3)
    pos[1] -= Q(4,3)
    neg[1] -= Q(3,500)
    for i, coefficient in enumerate((1, -5, 8, -4)):
        pos[i] -= Q(3,2000)*coefficient
    return pos, neg

B = budgets()
G = [[-i*y for i,y in enumerate(p) if i] for p in B]
V = tuple(Q(a,10000) for a in (
    931,-11368,-1061,1142,616,743,2338,5784,4142,-3269,-1936,12169,
    7270,-1883,2925,4092,-7149,7442,-5095,4114,-677,-7300,1765,-659))

def clip(x, high=1):
    return Q(max(0,min(high,x)))

@lru_cache(maxsize=None)
def law(y, negative):
    B0, grad = evalpoly(y,B[negative]), evalpoly(y,G[negative])
    if negative:
        u = Q(7,25)
        hit = clip(V[12] + ((1-V[12])/u - V[13]*u)*y + V[13]*y*y)
        miss = clip(y*y*(V[14]+V[15]*y))
        H = evalpoly(y,V[16:19])
        R = evalpoly(y,V[19:22])
        return B0,grad,Q(0),hit,miss,H,Q(0),Q(0),R,Q(0)
    x = 2*y-1
    q = abs(x)
    s = Q(131,100)**3
    u = Q(63,100)
    cubic = (1-V[0]*u*u-s*u/2)/u**3
    r = clip(q*s/2 + q*q*((V[0]+q*cubic) if x>0 else V[1]+q*V[2]))
    H = (1-r)*(1+(2+s)*x/12) + q*q*evalpoly(q,V[3:6] if x>0 else V[6:8])
    M = 1 + q*V[8 if x>0 else 9]
    F = 1 + q*V[10 if x>0 else 11]
    e = Q(max(0, (y-Q(163,200))*Q(200,37)))
    U = clip(e*(V[22]+(1-e)*V[23]))
    return B0,grad,r,Q(1),Q(0),H,M,F,Q(0),U

def local(p, q, r, t):
    a,b,c = p[0],q[0],r[0]
    _,ga,ra,ha,la,Ha,Ma,Fa,_,_ = law(*p)
    _,gb,rb,hb,lb,Hb,Mb,Fb,_,_ = law(*q)
    Bc,_,_,_,_,_,_,_,V0,U0 = law(*r)
    eta_a,eta_b = Q(2*a>1),Q(2*b>1)
    masses = [(t,ha,hb),(a-t,ha,lb),(b-t,la,hb),(1-a-b+t,la,lb)]
    endpoints = sorted([Q(0),ra,rb,Q(1)])
    profit = Q(0)
    for x0,x1 in zip(endpoints,endpoints[1:]):
        if x0==x1:
            continue
        for mass,x,y in masses:
            if x0<ra:x=eta_a
            if x0<rb:y=eta_b
            resolved = 1-(1-x)*(1-y)
            error = x*y if r[1] else x*(1-y)+y*(1-x)
            profit += (x1-x0)*mass*(Bc*resolved-error)
    cov = t-a*b
    overlap = min(ra,rb)*(1-max(ra,rb))
    gram = Q(4,3)*(cov*Ha*Hb+overlap*(Ma*Mb*cov+Fa*Fb*(eta_a-a)*(eta_b-b)))
    row_g = U0*(ga-gb)*(a-b)/(1-c) if c<1 else Q(0)
    row_t = V0*(ga*(t-c*b)+gb*(t-c*a))/2
    return profit-gram-row_g-row_t

def total(p,q,r,t):
    return local(p,q,r,t)+local(q,r,p,t)+local(r,p,q,t)

def domain(xs):
    types = [(x,s) for x in xs for s in (0,1)
             if (s and x<=Q(705,1000)) or (not s and x>=Q(165,1000))]
    for p,q,r in combinations_with_replacement(types,3):
        lo=max(0,q[0]+r[0]-1)
        hi=p[0]
        if lo<=hi:
            yield p,q,r,Q(lo)
            if lo<hi:
                yield p,q,r,Q(hi)

def bounds(signs):
    return [(Q(0),Q('.705')) if s else (Q('.165'),Q(1)) for s in signs]

def six_volume(signs):
    # Integrate at fixed middle value b. The largest value is between
    # max(b,lc) and min(uc,1+ua-b). The smallest value lies in
    # [max(la,b+c-1), min(ua,b)]. Integration over c is explicit.
    (la,ua),(lb,ub),(lc,uc) = bounds(signs)
    def area(b):
        m = min(b,ua)
        low,high = max(b,lc),min(uc,1+ua-b)
        if m<=la or high<=low:return Q(0)
        t = 1+la-b
        return (m-la)*(high-low) - (max(Q(0),high-t)**2-max(Q(0),low-t)**2)/2
    # Every active branch is quadratic. Breakpoints occur at intersections
    # among the affine functions, so Simpson's rule on each piece is exact.
    lines = [(Q(0),u) for u in (la,ua,lb,ub,lc,uc,Q(1))]
    lines += [(Q(1),Q(0)),(Q(-1),1+ua),(Q(-1),1+la)]
    grid = {lb,ub}
    for (m,x),(n,y) in combinations(lines,2):
        if m!=n and lb<(y-x)/(m-n)<ub:
            grid.add((y-x)/(m-n))
    grid=sorted(grid)
    return sum((b-a)*(area(a)+4*area((a+b)/2)+area(b))
               for a,b in zip(grid,grid[1:]))

def diff(x,y):
    return tuple(a-b for a,b in zip(x,y))

def cross(x,y):
    a,b,c=x
    d,e,f=y
    return (b*f-c*e,c*d-a*f,a*e-b*d)

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

def features(verts):
    normals=[cross(diff(x,z),diff(y,z)) for x,y,z in combinations(verts,3)]
    edges=[diff(x,y) for x,y in combinations(verts,2)]
    return verts,normals,edges

def separate(X,Y):
    px,nx,ex=X
    py,ny,ey=Y
    def witness(d):
        if not any(d):return False
        a=[dot(d,v) for v in px]
        b=[dot(d,v) for v in py]
        return max(a)<=min(b) or max(b)<=min(a)
    return any(witness(d) for d in nx+ny) or any(
        witness(cross(e,f)) for e in ex for f in ey)

def geometry(signs,pieces):
    from math import lcm
    den=lcm(*(x.denominator for k,v in pieces for p in v for x in p))
    features_list=[]
    vol=0
    intervals=((Q('.165'),Q('.5')),(Q('.5'),Q('.815')),(Q('.815'),Q(1)),
               (Q(0),Q('.28')),(Q('.28'),Q('.705')))
    for types,tri in pieces:
        assert tuple(int(k>=3) for k in types)==signs
        for p in tri:
            a,b,c=p
            assert a<=b<=c and a>=b+c-1
            assert all(intervals[k][0]<=x<=intervals[k][1] for k,x in zip(types,p))
        verts=[tuple(int(x*den) for x in p) for p in tri]
        o,a,b,c=verts
        det=abs(dot(diff(a,o),cross(diff(b,o),diff(c,o))))
        assert det>0
        vol+=det
        features_list.append(features(verts))
    assert Q(vol,den**3)==six_volume(signs)
    assert all(separate(x,y) for x,y in combinations(features_list,2))
    return Q(vol,den**3)

@lru_cache(None)
def evaluation_vector(d,z):
    f=factorial(d)
    return [f//(factorial(i)*factorial(j)*factorial(k)*factorial(l))*
            z[0]**i*z[1]**j*z[2]**k*z[3]**l
            for i in range(d+1) for j in range(d-i+1)
            for k in range(d-i-j+1) for l in [d-i-j-k]]

def eval_at(c,d,z):
    return sum(x*y for x,y in zip(c,evaluation_vector(d,z)))

def direct_comparison(types,verts,upper):
    import a2_optex_positive as proof
    from math import prod
    d,den,arrays,lower=proof.coefficient_sets(types,verts,upper)
    tests=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    tests += [(1,1,1,1),(1,3,7,19),(17,4,9,2)]
    for z in tests:
        y=tuple(sum(w*v[i] for w,v in zip(z,verts))/sum(z) for i in range(3))
        t=y[0] if upper else max(Q(0),y[1]+y[2]-1)
        e=total(*[(x,k>=3) for x,k in zip(y,types)],t)
        assert e>=0
        val=eval_at(arrays[0],d,z)
        pos=1
        for gap,has in lower:
            if eval_at(gap,3,z)<0:
                val+=eval_at(arrays[pos],d,z)
            pos+=1+int(has)
        assert pos==len(arrays)
        phi=prod(1-x for x,k in zip(y,types) if k==2)
        assert Q(val,den*factorial(d)*sum(z)**d)==phi*e,(types,verts,z)
    return len(tests)

def audit():
    import a2_optex_positive as proof
    assert tuple(log_coefficients())==proof.P
    count=0
    for signs in product(range(2),repeat=3):
        pieces=list(proof.cells(signs))
        vol=geometry(signs,pieces)
        tests=sum(direct_comparison(types,verts,upper) for types,verts in pieces
                  for upper in (False,True))
        print("Signs",signs,"tetrahedra",len(pieces),"6*volume",vol,
              "direct comparisons",tests,flush=True)
        count+=tests
    print("All exact polynomial comparisons passed:",count)

if __name__=='__main__':
    print("B-minus derivatives at zero:",[factorial(k)*x for k,x in enumerate(B[1])])
    print("All-negative linear t coefficient per pivot:",-V[19]*G[1][0]-V[12]**2-Q(4,3)*V[16]**2)
    print("All-negative coefficient of ab+bc+ca:",-(2*V[12]-V[19])*G[1][0]+Q(4,3)*V[16]**2)
    points = sorted(set([Q(i,10) for i in range(11)]+
                        [Q(165,1000),Q(28,100),Q(705,1000),Q(815,1000)] +
                        [Q(1,10**8), Q(1,2)-Q(1,10**8), Q(1,2)+Q(1,10**8), 1-Q(1,10**8)]))
    X = list(domain(points))
    print("Exact tests:",len(X),flush=True)
    vals = [total(*x) for x in X]
    print("Zero, negative, min:",vals.count(0),sum(x<0 for x in vals),float(min(vals)),X[vals.index(min(vals))])
    assert min(vals)>=0
    audit()
