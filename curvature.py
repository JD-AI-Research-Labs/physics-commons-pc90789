"""Numerical cross-check of the curvature coefficient. No enclosure claimed."""
from itertools import combinations
from math import cos, sin, pi, sqrt
import numpy as np


def data(phases, j, phi):
    h = j+2.
    a = np.broadcast_to(np.eye(4)*h, phases.shape[:-1]+(4,4)).copy()
    da, dda = np.zeros_like(a), np.zeros_like(a)
    for i, l in combinations(range(4), 2):
        c = np.cos(phases[..., i]-phases[..., l])/3
        gamma = 2*phi+((i ^ l)-1)*2*pi/3
        for mat, w in [(a, -h-(4-j)*cos(gamma)), (da, 2*(4-j)*sin(gamma)),
                       (dda, 4*(4-j)*cos(gamma))]:
            mat[..., i, l] = mat[..., l, i] = c*w
    return a, da, dda


def test(j, n):
    h = j+2.
    phases = np.zeros((n, n, n, 4))
    u = pi*(np.arange(n)+0.5)/n
    phases[..., 1:] = np.stack(np.meshgrid(u, u, u), axis=-1)
    a, da, dda = data(phases, j, 0.)
    eigen, o = np.linalg.eigh(a)
    assert np.min(eigen)>0
    d = np.sqrt(eigen)
    q = sqrt(h)/(2*d)
    b = o.swapaxes(-1,-2) @ da @ o
    c = o.swapaxes(-1,-2) @ dda @ o
    x, y = d[..., :, None], d[..., None, :]
    dq = -sqrt(h)*b/(2*x*y*(x+y))
    generator = dq/(2*q[..., None, :])
    lq = generator*q[..., None, :]
    np.testing.assert_allclose(lq+lq.swapaxes(-1,-2), dq, atol=1e-12)
    # Differentiate tr(sqrt(h*A)) twice. Tr(Q*A'') alone would
    # keep the original covariance fixed under the displacement.
    bare = np.mean(np.sum(np.diagonal(c,axis1=-1,axis2=-2)*q,axis=-1))/8
    curv = bare + np.mean(np.sum(dq*b,axis=(-2,-1)))/8
    correction = np.mean(np.sum(x*x*dq**2/q[...,None,:],axis=(-2,-1)))/4
    np.testing.assert_allclose(bare, curv+correction, atol=1e-11)

    def g(phi):
        values = np.linalg.eigvalsh(data(phases, j, phi)[0])
        return np.mean(np.sqrt(h*values).sum(axis=-1))/8

    step = 0.002
    fd = (16*(g(step)+g(-step))-g(2*step)-g(-2*step)-30*g(0.))/(12*step**2)
    assert 0 < curv < bare and abs(fd-curv)<1e-8
    print(f"{j:4.2f} {n:4} {bare:11.7f} {curv:11.7f} {fd:11.7f} {sqrt(h*curv):11.7f}")


print("j    size  fixed_cov.   curvature   diff.test  coefficient")
for j in (0.25, 0.5, 1., 2.):
    for n in (12, 24):
        test(j, n)
