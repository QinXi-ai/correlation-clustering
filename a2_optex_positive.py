"""Independent integer check of the signed prefix inequality.

All arithmetic in the certificate is rational or integral. The four
variables of H are barycentric coordinates on one tetrahedron.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from functools import lru_cache
from math import factorial, lcm, prod
from collections import Counter
import time


def determinant(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])+
            a[1]*(b[2]*c[0]-b[0]*c[2])+
            a[2]*(b[0]*c[1]-b[1]*c[0]))


def volume(v):
    return abs(determinant(*[tuple(x-y for x,y in zip(p,v[0])) for p in v[1:]]))


def halfspace_value(plane,p):
    return plane[0]+sum(x*y for x,y in zip(plane[1:],p))


def tetrahedra(planes):
    # Pull from a vertex of the polytope, and then a vertex of each
    # opposite face. Edges are intersections of different facets.
    vertices=set()
    for triple in combinations(planes,3):
        rhs,*cols=zip(*triple)
        det=determinant(*cols)
        if not det:
            continue
        v=tuple(Q(-determinant(*[rhs if j==i else c for j,c in enumerate(cols)]),det)
                for i in range(3))
        if all(halfspace_value(p,v)>=0 for p in planes):
            vertices.add(v)
    if len(vertices)<4:
        return
    a=min(vertices)
    faces={frozenset(v for v in vertices if halfspace_value(p,v)==0) for p in planes}
    faces=sorted([f for f in faces if len(f)>=3],key=sorted)
    for f in faces:
        if a in f:
            continue
        b=min(f)
        for edge in sorted({f&g for g in faces if g!=f},key=sorted):
            if b in edge or len(edge)!=2:
                continue
            tet=(a,b,*sorted(edge))
            if volume(tet):
                yield tet


def cells(signs=(0,0,0)):
    # Ordered overlaps a<=b<=c. The constraint b+c<=1+a is necessary
    # and sufficient for the two triple-mass endpoints to be ordered.
    master=[(0,-1,1,0),(0,0,-1,1),(1,1,-1,-1)]
    for i,neg in enumerate(signs):
        f=tuple(200*int(j==i) for j in range(3))
        master.extend([(0 if neg else -33,*f),(141 if neg else 200,*(-x for x in f))])
    target=sum(volume(v) for v in tetrahedra(master))
    actual=0
    cuts=((33,100),(100,163),(163,200),(0,56),(56,141))
    for types in product(*[range(3,5) if z else range(3) for z in signs]):
        if any(cuts[types[i]][0]>=cuts[types[j]][1] for i,j in combinations(range(3),2)):
            continue
        extra=[]
        for i,k in enumerate(types):
            f=tuple(200*int(j==i) for j in range(3))
            extra.extend([(-cuts[k][0],*f),(cuts[k][1],*(-x for x in f))])
        mixed=[(i,j) for i,j in combinations(range(3),2) if types[i]==0<types[j]<3]
        if (1,2) not in mixed and sum(cuts[k][0] for k in types[1:])<200<sum(cuts[k][1] for k in types[1:]):
            mixed.append((1,2))
        for sides in product((-1,1),repeat=len(mixed)):
            walls=[(-sign,*(sign*int(i in ij) for i in range(3)))
                   for ij,sign in zip(mixed,sides)]
            for vertices in tetrahedra(list(dict.fromkeys(master+extra+walls))):
                assert (all(v[1]+v[2]>=1 for v in vertices) or
                        all(v[1]+v[2]<=1 for v in vertices))
                actual+=volume(vertices)
                yield types,vertices
    assert actual==target


@lru_cache(None)
def exps(d):
    return tuple((i,j,k,d-i-j-k) for i in range(d+1)
                 for j in range(d-i+1) for k in range(d-i-j+1))


@lru_cache(None)
def idx(d):
    return {e:i for i,e in enumerate(exps(d))}


@lru_cache(None)
def mapping(a,b):
    where=idx(a+b)
    return [[where[(i+I,j+J,k+K,l+L)] for I,J,K,L in exps(b)] for i,j,k,l in exps(a)]


def convolution(a,b,x,y):
    if a==0:return [x[0]*t for t in y]
    if b==0:return [y[0]*t for t in x]
    if a>b:return convolution(b,a,y,x)
    z=[0]*len(exps(a+b))
    for v,row in zip(x,mapping(a,b)):
        if v:
            for w,j in zip(y,row):
                z[j]+=v*w
    return z


@lru_cache(None)
def scales(d):
    return [prod(factorial(i) for i in e) for e in exps(d)]


@lru_cache(None)
def multinomial(d):
    n=factorial(d)
    return [n//s for s in scales(d)]


class H:
    __slots__=('deg','v','den')
    def __init__(self,d,x,den=1):
        self.deg=d
        self.v=x
        self.den=den

    @staticmethod
    def linear(values):
        den=lcm(*(v.denominator for v in values))
        return H(1,[int(x*den) for x in reversed(values)],den)

    @staticmethod
    def constant(x):
        return x if isinstance(x,H) else H(0,[x.numerator],x.denominator)

    def elevate(self,d):
        if self.deg==d:return self
        assert self.deg<d
        e=d-self.deg
        return H(d,convolution(self.deg,e,self.v,multinomial(e)),self.den)

    def __add__(self,t):
        t=H.constant(t)
        d=max(self.deg,t.deg)
        a=self.elevate(d)
        b=t.elevate(d)
        den=lcm(a.den,b.den)
        l,r=den//a.den,den//b.den
        return H(d,[x*l+y*r for x,y in zip(a.v,b.v)],den)

    __radd__=__add__

    def __neg__(self):
        return H(self.deg,[-x for x in self.v],self.den)

    def __sub__(self,t):
        return self+(-t)

    def __rsub__(self,t):
        return t+(-self)

    def __mul__(self,t):
        t=H.constant(t)
        return H(self.deg+t.deg,convolution(self.deg,t.deg,self.v,t.v),self.den*t.den)

    __rmul__=__mul__

    def __truediv__(self,v):
        return self*Q(1,v)

    def bernstein(self,d,den):
        a=self.elevate(d)
        assert den%a.den==0
        scale=den//a.den
        return [x*y*scale for x,y in zip(a.v,scales(d))]


def poly(x,p):
    v=p[-1]
    for c in reversed(p[:-1]):
        v=v*x+c
    return v


R=Q(131,100)**3
S=R/2
P=tuple(Q(i,10**9) for i in (540054274,145829309,26251914,3544364,382829,34458,2658))
OFF=(R-1)*Q(2,3)-poly(Q(3,2),P)
D=Q(50979989,50009400)


def high_r(x):
    return x*(S+x*(Q('.0931')+D*x))


def arm(y,k):
    x=2*y-1
    q=x if k else -x
    p=poly(2-y,P)
    dp=poly(2-y,[j*v for j,v in enumerate(P) if j])
    if k>=3:
        B=y*(4+(5-4*y)*p)/3-Q(3,500)*y
        G=(-4-(5-8*y)*p+y*(5-4*y)*dp)/3+Q(3,500)
        zero=H.constant(0)
        hit=(Q('.727')+y*(Q('1.027724')-Q('.1883')*y)
             if k==3 else H.constant(1))
        miss=y*y*(Q('.2925')+Q('.4092')*y)
        W=Q('-.7149')+y*(Q('.7442')-Q('.5095')*y)
        V=Q('.4114')-y*(Q('.0677')+Q('.73')*y)
        return B,G,zero,hit*y+miss*(1-y),zero,W,zero,zero,zero,hit-miss,V
    p+=OFF
    B=(1-y)*((4-2*x*p)/3-Q(3,2000)*x*x)
    G=(4+(6-8*y)*p-2*(1-y)*x*dp)/3+Q(3,2000)*x*(5-6*y)
    if k==0:
        r=q*(S-q*(Q('1.1368')+Q('.1061')*q))
        h=Q('.2338')+Q('.5784')*q
        M=1-Q('.3269')*q
        F=1+Q('1.2169')*q
    else:
        r=high_r(q) if k==1 else H.constant(1)
        h=Q('.1142')+q*(Q('.0616')+Q('.0743')*q)
        M=1+Q('.4142')*q
        F=1-Q('.1936')*q
    W=(1-r)*(1+(2+R)*x/12)+q*q*h
    A=int(k>0)-y
    m=y+r*A
    v=(y-Q('.815'))*Q(200,37)
    u=v*(Q('.1106')+Q('.0659')*v) if k==2 else H.constant(0)
    return B,G,r,m,A,W,M,F,u,1-r,H.constant(0)


def coefficient_sets(types,vertices,upper):
    y=tuple(H.linear(v) for v in zip(*vertices))
    t=H.linear([v[0] if upper else max(0,v[1]+v[2]-1) for v in vertices])
    profiles=[arm(a,k) for a,k in zip(y,types)]
    top=[i for i,k in enumerate(types) if k==2]
    denominator=prod((1-y[i] for i in top),start=H.constant(1))
    base=H.constant(0)
    alts=[]
    for k in range(3):
        i,j=[l for l in range(3) if l!=k]
        a,b,c=y[i],y[j],y[k]
        _,ga,ra,ma,za,wa,Ma,Fa,_,da,_=profiles[i]
        _,gb,rb,mb,zb,wb,Mb,Fb,_,db,_=profiles[j]
        B,_,_,_,_,_,_,_,u,_,V=profiles[k]
        cov=t-a*b
        neg=types[k]>=3
        weight=(-1 if neg else 2)-B
        raw=(B-int(not neg))*(ma+mb)+weight*(ma*mb+da*db*cov)
        raw-=Q(4,3)*wa*wb*cov
        if neg:
            raw-=V*(ga*(t-c*b)+gb*(t-c*a))/2
        if types[i]<2 and types[j]<2:
            # Coefficient of min(ra,rb)-ra*rb.
            C=weight*(za*zb+cov)-Q(4,3)*(Fa*Fb*za*zb+Ma*Mb*cov)
            if types[i]==types[j]==1:
                rmin=ra
            elif types[i]==types[j]==0:
                rmin=rb
                alts.append((ra-rb,C*denominator,None))
            elif all(v[i]+v[j]>=1 for v in vertices):
                rmin=ra
            else:
                assert all(v[i]+v[j]<=1 for v in vertices)
                rmin=rb
                # The high-side polynomial is increasing on [0,infinity).
                # For u=1-2a >= v=2b-1, rb - (high_r(u)-ra)
                # is a lower bound on the true minimum, to second order.
                alts.append((ra-rb,C*denominator,ra-high_r(1-2*a)))
            raw+=C*(rmin-ra*rb)
        base+=raw*denominator
        if k in top:
            other=prod((1-y[v] for v in top if v!=k),start=H.constant(1))
            base-=other*u*(ga-gb)*(a-b)
    polys=[base]
    for gap,C,tangent in alts:
        polys.append(C*gap)
        if tangent is not None:
            polys.append(C*tangent)
    deg=max(p.deg for p in polys)
    den=lcm(*(p.den for p in polys))
    arrays=[p.bernstein(deg,den) for p in polys]
    lower=[]
    for gap,C,tangent in alts:
        lower.append((gap.bernstein(3,gap.den),tangent is not None))
    return deg,den,arrays,lower


@lru_cache(None)
def lines(d,i,j):
    pos=idx(d)
    paths=[]
    for e in exps(d):
        if e[j]:continue
        line=[]
        u=list(e)
        for k in range(e[i]+1):
            u[i],u[j]=e[i]-k,k
            line.append(pos[tuple(u)])
        paths.append(line)
    return paths


def bisect(c,d,i,j):
    lo,hi=[0]*len(c),[0]*len(c)
    for line in lines(d,i,j):
        x=[c[h] for h in line]
        for k in range(len(line)):
            lo[line[k]]=x[0]<<(d-k)
            hi[line[-1-k]]=x[-1]<<(d-k)
            x=[a+b for a,b in zip(x,x[1:])]
    return lo,hi


def resolve(arrays,lower):
    base=arrays[0]
    rest=[base]
    keep=[]
    z=1
    for gap,has in lower:
        diff=arrays[z]
        if min(gap)>=0:
            pass
        elif max(gap)<=0:
            base=[v+w for v,w in zip(base,diff)]
        else:
            rest.extend(arrays[z:z+1+has])
            keep.append((gap,has))
        z+=1+has
    assert z==len(arrays)
    rest[0]=base
    return rest,keep


def worst(arrays,lower):
    base=arrays[0]
    if len(arrays)==1:
        m=min(base)
        return m,base.index(m)
    choices=[]
    z=1
    for _,has in lower:
        choices.append(arrays[z:z+1+has])
        z+=1+has
    best=None
    # Each uncertain minimum can use the exact two alternatives or the
    # enclosing interval between rb and rb-(high_r(u)-ra). The choices
    # are made once for the entire tetrahedron, never per coefficient.
    for options in product(*choices):
        vals=base
        for delta in options:
            vals=[v+min(0,d) for v,d in zip(vals,delta)]
        m=min(vals)
        if m>=0:return m,0
        if best is None or m>best[0]:
            best=m,vals.index(m)
    return best


def verify(types,vertices,upper,maxdepth=48,maxnodes=50000):
    d,den,start,lower=coefficient_sets(types,vertices,upper)
    stack=[(0,start,lower,vertices)]
    count=Counter()
    while stack:
        depth,arrays,lower,v=stack.pop()
        arrays,lower=resolve(arrays,lower)
        m,index=worst(arrays,lower)
        if m>=0:
            count[depth]+=1
            continue
        e=exps(d)[index]
        active=[i for i,k in enumerate(e) if k]
        # First refine the cone of directions around a zero vertex.
        move=[i for i in active if v[i]!=(Q(1,2),)*3 and v[i][2]!=1]
        if len(move)>=2 and types!=(0,0,0):
            active=move
        if len(active)==1 or depth>10 and depth%3==0:
            active=range(4)
        if depth>=maxdepth or sum(count.values())>maxnodes:
            print('unresolved',types,upper,depth,e,'leaves',sum(count.values()),
                  'min',m/(den*factorial(d)*2**(d*depth)),flush=True)
            for x in v:
                print(' ',tuple(float(k) for k in x))
            raise ArithmeticError
        pairs=combinations(active,2) if len(active)>1 else [(min(active[0],j),max(active[0],j))
                                                        for j in range(4) if j!=active[0]]
        i,j=max(pairs,key=lambda ij:sum((a-b)**2 for a,b in zip(v[ij[0]],v[ij[1]])))
        mid=tuple((a+b)/2 for a,b in zip(v[i],v[j]))
        arr0,arr1=zip(*(bisect(c,d,i,j) for c in arrays))
        left,right=[],[]
        for gap,has in lower:
            a,b=bisect(gap,3,i,j)
            left.append((a,has))
            right.append((b,has))
        stack.append((depth+1,arr1,right,v[:i]+(mid,)+v[i+1:]))
        stack.append((depth+1,arr0,left,v[:j]+(mid,)+v[j+1:]))
    return d,count


def main(start=0,stop=None,signs=(0,0,0)):
    t0=time.perf_counter()
    pieces=list(cells(signs))
    stats=Counter()
    print('tetrahedra',len(pieces),'types',Counter(t for t,v in pieces),flush=True)
    for k,(types,v) in enumerate(pieces):
        if k<start or (stop is not None and k>=stop):continue
        for upper in (False,True):
            d,count=verify(types,v,upper)
            stats.update(count)
            print(k,types,int(upper),'degree',d,'leaves',sum(count.values()),'depth',max(count),
                  'seconds',round(time.perf_counter()-t0,3),flush=True)
    print('leaves',sum(stats.values()),'max depth',max(stats,default=0))


if __name__=='__main__':
    import sys
    if len(sys.argv)>1 and sys.argv[1]=='all':
        for signs in product(range(2),repeat=3):
            print('signs',signs)
            main(signs=signs)
    else:
        main(*map(int,sys.argv[1:]))
