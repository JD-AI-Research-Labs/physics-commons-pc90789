from fractions import Fraction as F
from itertools import permutations
from math import prod
from random import Random

def unit(t): return (1-t*t)/(1+t*t), 2*t/(1+t*t)
def mul(*args):
    a,b=1,0
    for c,d in args: a,b=a*c-b*d,a*d+b*c
    return a,b
def conj(x): return x[0], -x[1]
def direct(theta,w,t):
    def entry(i,j):
        if i==j:return t
        return -w[(i^j)-1]*mul(theta[i],conj(theta[j]))[0]
    return sum((-1)**sum(v>x for i,v in enumerate(p) for x in p[i+1:])*prod(entry(i,j) for i,j in enumerate(p)) for p in permutations(range(4)))
def formula(theta,w,t):
    x=[mul(theta[0],theta[i],conj(theta[i%3+1]),conj(theta[(i+1)%3+1]))[0] for i in [1,2,3]]
    V=[(x[(i+1)%3]+x[(i+2)%3])*w[i]**2/2 for i in range(3)]
    y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
    return t**4-t**2*sum(w[i]**2*(1+y[i]) for i in range(3))-2*t*prod(w)*(1+sum(y))+2*sum(v*v for v in V)-sum(V)**2
rng=Random(72)
count=0
for h in [F(0),F(1,7),F(1),F(3)]:
    for z in [F(0),F(5,9),F(7)]:
        T=6+6*h+z
        for trial in range(4):
            theta=[unit(F(rng.randrange(9),rng.randrange(1,15))) for i in range(4)]
            prev=-1
            for v in [F(0),F(1,8),F(2,7),F(1,3)]:
                u=12*v*v/(1+3*v*v);rad=12*v/(1+3*v*v)
                assert rad**2==3*u*(4-u)
                tot=1
                for w in permutations([6+2*h-2*u,2*h+u+rad,2*h+u-rad]):
                    d=direct(theta,w,T)
                    assert d==formula(theta,w,T)
                    count+=1
                    tot*=d
                assert tot>=prev
                if z>0:assert tot>prev
                prev=tot
print(count,'exact rational determinant comparisons passed.')
