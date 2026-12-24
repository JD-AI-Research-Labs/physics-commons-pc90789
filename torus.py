"""Local verification of the full-torus polar pairing and energies."""
from itertools import product, combinations
import numpy as np
from math import pi, sin, cos, sqrt

def verify(L, j, phi):
    h = 2+j
    coords = [(0,0,0), (0,1,1), (1,0,1), (1,1,0)]
    sites = {x:i for i,x in enumerate(x for x in product(range(2*L), repeat=3) if sum(x)%2==0)}
    N = 4*len(sites)
    assert N == 16*L**3
    tetra = []
    for x in sites:
        for sign in [0,1]:
            row = []
            for n, y in enumerate(coords):
                p = tuple((v+sign*w)%(2*L) for v,w in zip(x,y))
                row.append(4*sites[p]+n)
            tetra.append(row)
    assert len({tuple(sorted(pair)) for T in tetra for pair in combinations(T,2)}) == 3*N
    M = np.eye(8)*h/2
    for m,n in combinations(range(4),2):
        a,b = slice(2*m,2*m+2),slice(2*n,2*n+2)
        d = 2*pi*((m^n)-1)/3
        R = np.array([[cos(d),-sin(d)],[-sin(d),-cos(d)]])
        M[a,b]=M[b,a]=(-h*np.eye(2)+(4-j)*R)/6
    val,O=np.linalg.eigh(M)
    val[:2]=0
    Mhalf = O @ np.diag(np.sqrt(val)) @ O.T
    xs = Mhalf[:,::2]
    ys = Mhalf[:,1::2]
    tang = -sin(phi)*xs+cos(phi)*ys
    F = np.zeros((4*N,N))
    for k,row in enumerate(tetra):
        F[8*k:8*k+8,row] = tang
    e,O=np.linalg.eigh(F.T @ F)
    assert abs(e[0])<1e-10 and e[1]>1e-8
    U = F @ O[:,1:] @ np.diag(1/np.sqrt(e[1:])) @ O[:,1:].T
    # Invariant linear functional tested on unit coordinate vectors.
    coeff_t = np.stack([np.sum(U[8*k:8*k+8,row]*tang,axis=0) for k,row in enumerate(tetra)])
    target = np.sqrt(e[1:]).sum()/(2*N)
    discrepancy = np.max(abs(coeff_t-target))
    for B in (xs,ys):
        coeff = np.stack([np.sum(U[8*k:8*k+8,row]*B,axis=0) for k,row in enumerate(tetra)])
        discrepancy=max(discrepancy, np.ptp(coeff))
    e1 = np.sqrt(e[1:]*h).sum()/(2*N)-h/2
    k = (np.array(list(product(range(2*L), repeat=3))) * 2*pi/L).T
    x,y,z = k[1]/4,k[2]/4,k[0]/4
    a,b,c = sin(phi-pi/3),sin(phi+pi/3),sin(phi)
    xy,yz,xz = (4*a*b-j*c*c)/3, (-4*c*a-j*b*b)/3,(-4*c*b-j*a*a)/3
    C = np.zeros((len(x),4,4))
    for (m,n),w,p in zip(combinations(range(4),2),[xy,yz,xz,xz,yz,xy],[x+y,y+z,x+z,x-z,y-z,x-y]):
        C[:,m,n]=C[:,n,m]=w*np.cos(p)
    ev=np.linalg.eigvalsh(2*C+h*np.eye(4)).ravel()
    ev[np.abs(ev)<1e-10]=0
    np.testing.assert_allclose(np.sort(ev),np.repeat(e,2),atol=1e-10,rtol=0.)
    e2=np.sqrt(h*ev).sum()/(4*N)-h/2
    assert discrepancy < 1e-10 and abs(e1-e2)<1e-10
    print(f"{L:d} {j:5.2f} {phi:4.2f} {e1:12.7f} {abs(e1-e2):.2e} {discrepancy:.2e}")

print("L j phi finite_Delta energy_error incidence_error")
for L in (2,3):
    for j,phi in ((.01,.71),(.5,0.),(1.,pi/6),(4.,1.26),(17.,.094)):
        verify(L,j,phi)
