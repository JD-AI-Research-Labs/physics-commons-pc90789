"""Independent normalization tests for PC-90789. Requires NumPy."""
from itertools import combinations
from math import cos, sin, pi, sqrt
import numpy as np

# Index n has the sign triple z_n * sqrt(3).
signs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
frames = np.stack([signs * [-2, 1, 1] / sqrt(6),
                   signs * [0, -1, 1] / sqrt(2)], axis=2)
positions = (1 + signs) / 8
edges = list(combinations(range(4), 2))


def compare(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=2e-12)


def check_bonds(j):
    h, g = 2+j, 4-j
    tetra = h/2 * np.eye(8)
    for i, l in edges:
        r = (positions[i] - positions[l]) * sqrt(8)
        compare(r @ r, 1)
        geometric = frames[i].T @ (np.eye(3) + j*np.outer(r, r)) @ frames[l]
        delta = 2*pi*((i ^ l)-1)/3
        reflection = np.array([[cos(delta), -sin(delta)],
                               [-sin(delta), -cos(delta)]])
        compare(geometric, (g*reflection - h*np.eye(2))/6)
        tetra[2*i:2*i+2, 2*l:2*l+2] = geometric
        tetra[2*l:2*l+2, 2*i:2*i+2] = geometric.T
    compare(np.linalg.eigvalsh(tetra),
            sorted([0]*2 + [(2*h+g)/3]*3 + [(2*h-g)/3]*3))
    return tetra


def check_paper(j, phi, tetra, k):
    # Direct use of Eqs. (6)-(7) after the axis permutation.
    x, y, z = k[1]/4, k[2]/4, k[0]/4
    m, p, f = sin(phi-pi/3), sin(phi+pi/3), sin(phi)
    xy, yz, xz = (4*m*p-j*f*f)/3, (-4*f*m-j*p*p)/3, (-4*f*p-j*m*m)/3
    vals = [xy*cos(x+y), yz*cos(y+z), xz*cos(x+z),
            xz*cos(x-z), yz*cos(y-z), xy*cos(x-y)]
    tangent = [-sin(phi), cos(phi)]
    for (i, l), value in zip(edges, vals):
        t = tangent @ tetra[2*i:2*i+2, 2*l:2*l+2] @ tangent
        compare(t*cos((positions[i]-positions[l]) @ k), value)


def integral(j, phi, size):
    # Midpoints on a primitive reciprocal cell. The three relative
    # sublattice phases run through intervals of length pi.
    h = 2+j
    u = pi*(np.arange(size)+0.5)/size
    y, z = np.meshgrid(u, u)
    matrix = np.zeros((size, size, 4, 4)) + np.eye(4)*h
    total = 0.
    for x in u:
        phases = [0, x, y, z]
        for i, l in edges:
            delta = 2*pi*((i ^ l)-1)/3
            entry = -(h+(4-j)*cos(2*phi+delta))/3
            matrix[..., i, l] = matrix[..., l, i] = (
                entry*np.cos(phases[i]-phases[l]))
        ev = np.linalg.eigvalsh(matrix)
        assert np.min(ev) > 0
        total += np.sqrt(h*ev).sum()
    return total/(8*size**3)-h/2


if __name__ == "__main__":
    for j in (0.25, 0.5, 1., 2., 4., 6.):
        t = check_bonds(j)
        for phi in (0., pi/6, 0.271, 1.23):
            for k in ([0., 0., 0.], [1., -2., 4.], [0.2, 1.8, 2.7]):
                check_paper(j, phi, t, k)
    print("All six bond types, tetrahedron spectra and paper coefficients passed.")
    print("Midpoint estimates only")
    print("j    size    Delta(0)    Delta(pi/6)   difference")
    for j in (0.5, 1., 4., 6.):
        for size in (24, 48):
            a, b = [integral(j, phi, size) for phi in (0., pi/6)]
            print(f"{j:3.1f} {size:5d} {a:12.7f} {b:14.7f} {b-a:12.7f}")
