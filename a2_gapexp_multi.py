"""Independent rational check of the two- and three-negative domains.

Use only the Python standard library.  Intersect the inequalities by
Cramer's rule, cone their facets and recover homogeneous Bernstein
coefficients by forward differences on a four-dimensional integer grid.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, lcm, prod
from time import perf_counter


# Ascending coefficients.  Work in Q[x] only while preparing the one-arm
# functions, whose common scales make every evaluation an integer.
def add(*polys):
    out=[Q(0)]*max(map(len,polys))
    for p in polys:
        for i,a in enumerate(p):
            out[i]+=a
    return out


def mul(*polys):
    out=[Q(1)]
    for p in polys:
        if isinstance(p,(int,Q)):
            p=[Q(p)]
        new=[Q(0)]*(len(out)+len(p)-1)
        for i,x in enumerate(out):
            for j,y in enumerate(p):
                new[i+j]+=x*y
        out=new
    return out


def compose(p,q):
    v=[p[-1]]
    for x in reversed(p[:-1]):
        v=add([x],mul(v,q))
    return v


def deriv(p):
    return [i*x for i,x in enumerate(p) if i]


def at(p,x):
    ans=Q(0)
    for c in reversed(p):
        ans=ans*x+c
    return ans


H=Q(131,100)**3
SLOPE=H/2
PG=Q(8,9)*(1+SLOPE)
LOG=[Q(k,10**9) for k in
     (540054274,145829309,26251914,3544364,382829,34458,2658)]
OFF=(H-1)*Q(2,3)-at(LOG,Q(3,2))
F=Q(1,10000)
HIT=Q(28,100)
HI=Q(815,1000)
LOW=Q(165,1000)
CAP=Q(705,1000)
ONE=[Q(1)]
Y=[0,1]
OMY=[1,-1]
PLOG=compose(add([OFF],LOG),[2,-1])
NLOG=compose(LOG,[2,-1])
LAMBDA=Q(3,500)
PB=add(mul(Q(1,3),OMY,add([4],mul(2,[1,-2],PLOG))),
       mul(-LAMBDA,OMY,[Q(1,4),-1,1]))
NB=add(mul(Q(1,3),Y,add([4],mul([5,-4],NLOG))),mul(-LAMBDA,Y))
PGD=mul(-1,deriv(PB))
NGD=mul(-1,deriv(NB))


def arm_polys(branch):
    if branch in ('n','N'):
        hit=[7270*F,(1-7270*F)/HIT+1883*F*HIT,-1883*F] if branch=='n' else ONE
        miss=[0,0,2925*F,4092*F]
        gate=add(hit,mul(-1,miss))
        marginal=add(mul(gate,Y),miss)
        gram=[-7149*F,7442*F,-5095*F]
        exchange=[4114*F,-677*F,-7300*F]
        return marginal,gate,gram,exchange,[0],NB,NGD
    positive=branch!='l'
    x=[-1,2]
    u=x if positive else [1,-2]
    tip=2*HI-1
    cubic=(1-SLOPE*tip-931*F*tip**2)/tip**3
    r=compose([0,SLOPE,931*F,cubic] if positive
              else [0,SLOPE,-11368*F,-1061*F],u)
    if branch=='h':
        r=ONE
    gate=add(ONE,mul(-1,r))
    marginal=add(mul(gate,Y),r if positive else [0])
    fg=compose([1142*F,616*F,743*F] if positive else [2338*F,5784*F],u)
    gram=add(mul(gate,add(ONE,mul(3*PG/16,x))),mul(x,x,fg))
    row=[0]
    if branch=='h':
        A=mul(1/(1-HI),[-HI,1])
        row=mul(A,add([1765*F],mul(-659*F,add(ONE,mul(-1,A)))))
    return marginal,gate,gram,[0],row,PB,PGD


BRANCHES=('n','N','l','p','h')
POLYS={i:arm_polys(i) for i in BRANCHES}
DEGS=(4,3,4,2,2,8,7)
CA=lcm(*(Q(c).denominator for fields in POLYS.values() for p in fields[:5] for c in p))
CB=lcm(*(Q(c).denominator for p in (NB,PB,NGD,PGD) for c in p))


def scaled(poly,degree,mult):
    assert len(poly)<=degree+1
    vals=poly+[0]*(degree+1-len(poly))
    assert all(Q(c*mult).denominator==1 for c in vals)
    return tuple(int(mult*c) for c in vals)


INTEGER={i:tuple(scaled(p,d,CA if k<5 else CB)
                 for k,(p,d) in enumerate(zip(fields,DEGS)))
         for i,fields in POLYS.items()}


@lru_cache(maxsize=120000)
def arm(branch,y,d):
    out=[]
    for p in INTEGER[branch]:
        v=p[-1]
        power=1
        for w in reversed(p[:-1]):
            power*=d
            v=v*y+w*power
        out.append(v)
    return tuple(out)


def formula(branch,lev,yy,d):
    # lev=0,1,2 denotes the endpoints 0, a, b+c-1, respectively.
    t=(0,yy[0],yy[1]+yy[2]-d)[lev]*d
    vals=tuple(arm(i,y,d) for i,y in zip(branch,yy))
    scale=CB*d**8
    p=CA*d**4
    q=8*CB*d**6
    r=3*CA*d**5
    raw=0
    for i in range(3):
        j,k=i-2,i-1
        a,b=yy[j],yy[k]
        m1,g1,h1,_,_,_,G1=vals[j]
        m2,g2,h2,_,_,_,G2=vals[k]
        _,_,_,V,_,B,_=vals[i]
        cov=t-a*b
        J=m1*m2+cov*g1*g2
        if branch[i] in ('n','N'):
            raw+=6*(B*(m1+m2)*p-(scale+B)*J)
        else:
            raw+=6*((B-scale)*(m1+m2)*p+(2*scale-B)*J)
        raw-=q*cov*h1*h2
        raw-=r*V*(G1*(t-yy[i]*b)+G2*(t-yy[i]*a))
    # The row term for 0 <= a <= b <= a+1-c is bounded above by
    # u(c)*(G_neg(b)-G_neg(a)).  This removes the singular denominator.
    raw-=6*CA*d**7*vals[2][4]*(vals[1][6]-vals[0][6])
    return raw  # scale 6*CB*CA**2*d**16


def bernstein1(poly,l,h):
    q=compose(poly,[l,h-l])
    n=len(q)-1
    return tuple(sum(q[k]*Q(comb(i,k),comb(n,k)) for k in range(i+1))
                 for i in range(n+1))


def positive(poly,l,h):
    assert min(bernstein1(poly,l,h))>=0,(poly,l,h)


def constants():
    # The log coefficients underestimate every corresponding Taylor
    # coefficient.  Thus the error is nonnegative and increasing in 2-y.
    v=Q(31,231)
    loglower=4*sum(v**i/i for i in range(1,17,2))
    logupper=loglower+4*v**17/(17*(1-v*v))
    for bound in (loglower,logupper):
        assert all((10**9*bound**i)//factorial(i)==x*10**9
                   for i,x in enumerate(LOG,1))
    assert OFF>0
    assert at(PB,Q(1,2))==Q(2,3)
    assert at(PGD,Q(1,2))==PG
    assert at(PGD,1)==Q(123038094083,144000000000)>0
    assert min(bernstein1(add(PB,mul(-1,NB),[-1]),0,LOW))>0
    assert min(bernstein1(add(NB,mul(-1,PB),[-1]),CAP,1))>0
    assert min(bernstein1(deriv(NGD),0,CAP))>0
    for i,l,h in [('n',0,HIT),('N',HIT,CAP),('l',LOW,Q(1,2)),
                  ('p',Q(1,2),HI),('h',HI,1)]:
        m,g,H1,V,U,_,_=POLYS[i]
        miss=add(m,mul(-1,g,Y))
        hit=add(m,mul(g,OMY))
        for q in (m,miss,hit,V,U):
            positive(q,l,h)
            positive(add(ONE,mul(-1,q)),l,h)
    for a,b,x in [('n','N',HIT),('l','p',Q(1,2)),('p','h',HI)]:
        assert all(at(p,x)==at(q,x) for p,q in zip(POLYS[a],POLYS[b]))


# Geometry.  Each tuple (e,x,y,z) stands for e+x*a+y*b+z*c >= 0.
def dot(row,pt):
    return row[0]+sum(a*b for a,b in zip(row[1:],pt))


def det(a,b,c):
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))


def tets(rows):
    points=set()
    for side in combinations(rows,3):
        e,a,b,c=zip(*side)
        d=det(a,b,c)
        if d==0:
            continue
        x=(Q(-det(e,b,c),d),Q(-det(a,e,c),d),Q(-det(a,b,e),d))
        if all(dot(row,x)>=0 for row in rows):
            points.add(x)
    if len(points)<4:
        return
    root=min(points)
    facets=[frozenset(p for p in points if dot(row,p)==0) for row in rows]
    seen=set()
    for face in facets:
        if root in face or len(face)<3:
            continue
        anchor=min(face)
        for other in facets:
            edge=face & other
            if len(edge)!=2 or anchor in edge:
                continue
            tetra=(root,anchor,*sorted(edge))
            key=frozenset(tetra)
            if key in seen:
                continue
            seen.add(key)
            delta=[tuple(a-b for a,b in zip(pt,root)) for pt in tetra[1:]]
            if det(*delta):
                yield tetra


def volume(tetra):
    return abs(det(*(tuple(a-b for a,b in zip(pt,tetra[0]))
                     for pt in tetra[1:])))/6


INTERVALS={'n':(0,HIT),'N':(HIT,CAP),'l':(LOW,Q(1,2)),
           'p':(Q(1,2),HI),'h':(HI,1)}


def cells():
    for num in (3,2):
        for split in range(num+1):
            for last in (('',) if num==3 else ('l','p','h')):
                branch='n'*split+'N'*(num-split)+last
                rows=[(0,-1,1,0)]
                for i,k in enumerate(branch):
                    l,h=INTERVALS[k]
                    e=tuple(int(i==j) for j in range(3))
                    rows.extend([(-l,*e),(h,*[-v for v in e])])
                if num==3:
                    rows.append((0,0,-1,1))
                    for lev in (0,1):
                        yield branch,lev,rows
                else:
                    rows.append((1,1,-1,-1))
                    yield branch,1,rows
                    yield branch,0,rows+[(1,0,-1,-1)]
                    yield branch,2,rows+[(-1,0,1,1)]


@lru_cache(None)
def tuples(n,r=4):
    if r==1:
        return ((n,),)
    return tuple((x,*z) for x in range(n+1) for z in tuples(n-x,r-1))


@lru_cache(None)
def stencil(degree):
    allpoints=tuple(pt for n in range(degree+1) for pt in tuples(n))
    steps=[]
    for j in range(4):
        batches=defaultdict(list)
        for i,pt in enumerate(allpoints):
            batches[pt[:j]+pt[j+1:]].append(i)
        steps.append(tuple(line for line in batches.values() if len(line)>1))
    return allpoints,steps


# An evaluation outside the grid gives a separate check on the ordering
# of the four coordinates and the degree used for interpolation.
PROBE=(2,3,5,7)


@lru_cache(None)
def weights(degree):
    return [factorial(degree)//prod(factorial(k) for k in pt)
            *prod(x**k for x,k in zip(PROBE,pt)) for pt in tuples(degree)]


def coefficients(branch,lev,tetra):
    degree=16
    q=lcm(*(Q(x).denominator for p in tetra for x in p))
    t=tuple(tuple(int(q*x) for x in a) for a in zip(*tetra))
    points,steps=stencil(degree)
    vals=[0]
    for i,j,k,l in points[1:]:
        yy=tuple(i*a+j*b+k*c+l*d for a,b,c,d in t)
        raw=formula(branch,lev,yy,(i+j+k+l)*q)
        vals.append(raw)
    # Work backwards on each line to retain every forward difference.
    for step in steps:
        for line in step:
            v=[vals[i] for i in line]
            for start in range(1,len(v)):
                for i in range(len(v)-1,start-1,-1):
                    v[i]-=v[i-1]
                vals[line[start]]=v[start]
    bern=vals[-len(tuples(degree)):]
    # Delta^k of the homogeneous form is k! times its monomial
    # coefficient, or degree! times its Bernstein coefficient.
    yy=tuple(sum(x*y for x,y in zip(PROBE,col)) for col in t)
    direct=formula(branch,lev,yy,sum(PROBE)*q)
    assert sum(x*y for x,y in zip(bern,weights(degree)))==factorial(degree)*direct
    return bern


def main():
    if not __debug__:
        raise RuntimeError("run without Python optimization flags")
    constants()
    start=perf_counter()
    counts=Counter()
    volumes=Counter()
    for branch,lev,rows in cells():
        num=3 if branch[2] in 'nN' else 2
        for tetra in tets(rows):
            assert all(dot(row,x)>=0 for x in tetra for row in rows)
            volumes[num,lev]+=volume(tetra)
            bern=coefficients(branch,lev,tetra)
            assert len(bern)==969 and min(bern)>=0,(branch,lev,tetra,min(bern))
            counts[num,'tets']+=1
            counts[num,'coefficients']+=len(bern)
            counts[num,'zeros']+=bern.count(0)
    assert volumes[3,0]==volumes[3,1]==CAP**3/6
    assert volumes[2,1]==volumes[2,0]+volumes[2,2]==(1-LOW)*CAP**2/2-CAP**3/6
    assert volumes[2,2]==CAP**3/6
    assert counts[2,'tets']==102 and counts[3,'tets']==16
    print('Volumes',volumes)
    print(counts,'seconds',round(perf_counter()-start,2))


if __name__=='__main__':
    main()
