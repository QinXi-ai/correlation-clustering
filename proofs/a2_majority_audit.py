"""Independent certificate replay by integer finite differences.

Uses the standard library only.  Inputs are edge cuts in preorder.
The polynomial, joint probability and coefficient conversion are all
computed independently of the search in a2_majority_certificate.py.
"""
import json
from fractions import Fraction
from math import comb, lcm
from pathlib import Path

D = 12


def evaluate(a,b,c,t,s,minus):
    """Return 750000*s^12 times the residual at (a,b,c,t)/s."""
    if not s:
        return 0
    pairs = (a,b,c)
    m = [z*z*(3*s-2*z) for z in pairs]
    x = [2*z-s for z in pairs]
    s2 = s*s
    s3 = s2*s
    s4 = s2*s2
    h = [z*(200*s4-150*u*s3-137*u*u*s2+282*u**3*s-160*u**4)
         for z,u in zip(pairs,x)]
    k = [u*(540*s+53*u) for u in x]
    r = 0
    for i,j,l in ((0,1,2),(1,0,2),(2,0,1)):
        y,u,v = pairs[i],pairs[j],pairs[l]
        # Either at least two joint hits, or exactly one joint hit
        # followed in either order by the two kinds of exclusive hit.
        together = t*t*(3*s-2*t)+6*t*(u-t)*(v-t)
        decided = m[j]+m[l]-together
        if i==0 and minus:
            r -= 750000*together*s**9
        else:
            r += 250000*((s-4*y)*decided+3*s*together)*s4*s4
        w = t*s-u*v
        r -= 75*h[j]*h[l]*w
        r -= 12*k[j]*k[l]*w*w*s4
        r -= 250000*(4*s+x[j])*(4*s+x[l])*w**3*s4
    return r


def grid(n,limit=D):
    if n==0:
        yield ()
        return
    for i in range(limit+1):
        for rest in grid(n-1,limit-i):
            yield (i,)+rest


def get_differences(n):
    # Iterated univariate forward differences along the n axes.
    coords = list(grid(n))
    ix = {a:k for k,a in enumerate(coords)}
    actions = []
    for axis in range(n):
        stripes = []
        for key in grid(n-1,D-1):
            stripe = [ix[key[:axis]+(r,)+key[axis:]]
                      for r in range(D+1-sum(key))]
            stripes.append(stripe)
        actions.append(stripes)
    return coords,actions,[i for i,k in enumerate(coords) if sum(k)==D]


def check_leaf(vertices, minus, coords, actions, final):
    den = lcm(*(a.denominator for v in vertices for a in v))
    vectors = [tuple(int(a*den) for a in v) for v in vertices]
    values = []
    for pt in coords:
        a=b=c=t=0
        for z,(u,v,w,r) in zip(pt,vectors):
            a+=z*u
            b+=z*v
            c+=z*w
            t+=z*r
        values.append(evaluate(a,b,c,t,sum(pt)*den,minus))
    for stripes in actions:
        for ix in stripes:
            line = [values[i] for i in ix]
            for i in ix[1:]:
                line = [b-a for a,b in zip(line,line[1:])]
                values[i] = line[0]
    for i in final:
        if values[i]<0:
            raise ValueError(('negative coefficient',vertices,coords[i]))


def audit(initial, tree, minus):
    n = len(initial)
    schedule = get_differences(n)
    root = [tuple(Fraction(a,2) for a in v) for v in initial]
    stack = [(root,Fraction(1))]
    leaves = volume = 0
    for node in tree:
        v,vol = stack.pop()
        if node is None:
            check_leaf(v,minus,*schedule)
            leaves += 1
            volume += vol
            continue
        i,j,p,q = node
        if not (all(type(a) is int for a in node) and 0<=i<j<n and 0<p<q):
            raise ValueError(('bad split',node))
        mid = tuple(((q-p)*a+p*b)/q for a,b in zip(v[i],v[j]))
        stack.append((v[:i]+[mid]+v[i+1:],vol*(q-p)/q))
        stack.append((v[:j]+[mid]+v[j+1:],vol*p/q))
    if stack or volume!=1 or len(schedule[-1])!=comb(n-1+D,D):
        raise ValueError('incomplete replay')
    print('negative pairs',int(minus),'leaves',leaves,'volume',volume,
          'values',leaves*len(schedule[0]),'coefficients',leaves*len(schedule[-1]))


if __name__=='__main__':
    path = Path(__file__).with_name('a1_search_results')/'a2_majority_tree.json'
    mixed,positive = json.loads(path.read_text(encoding='ascii'))
    base = [(0,0,0,0),(0,0,2,0),(0,1,1,0)]
    audit(base,mixed,True)
    audit(base+[(1,1,1,0),(2,2,2,2)],positive,False)
