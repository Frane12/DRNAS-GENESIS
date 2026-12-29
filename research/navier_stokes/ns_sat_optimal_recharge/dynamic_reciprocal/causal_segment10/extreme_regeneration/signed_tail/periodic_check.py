"""Independent replay of section 5 of DRNAS_zajednicka_ograda_G.md.

Volume means on a shifted 2*pi torus. The third direction is constant.
Run with Python 3, NumPy and SciPy. No external files or field archives.
"""
import numpy as np
from scipy.integrate import simpson

NU, B, C1, C2, END = 0.11, 0.03, 0.045, 0.035, 0.45
# n, nt, direct, reconstructed, absolute defect as printed in the attachment
REFERENCE = (
    (96, 201, -0.01432067, -0.01444450, 1.2383e-4),
    (192, 241, -0.01432068, -0.01433591, 1.5225e-5),
    (384, 321, -0.01432101, -0.01432256, 1.5501e-6),
)


def replay(n, nt, offset=(0.37, 0.19)):
    x = (np.arange(n)[:, None] + offset[0]) * (2*np.pi/n)
    y = (np.arange(n)[None, :] + offset[1]) * (2*np.pi/n)
    # Spatial factors at a=1
    ux, uy = np.sin(x)*np.cos(y), -np.cos(x)*np.sin(y)
    m, k = np.cos(x)*np.cos(y), np.sin(x)*np.sin(y)
    gx, gy = np.sin(2*x)/2, np.sin(2*y)/2
    g0 = np.hypot(gx, gy)
    ex, ey = gx/g0, gy/g0
    cx, cy = np.cos(2*x), np.cos(2*y)
    dx, dy = ex*cx, ey*cy
    rad = dx**2 + dy**2
    # g0^2 |grad e|^2
    turn = (ey*cx)**2 + (ex*cy)**2
    sig0 = ux*dx + uy*dy

    # For T=-G tensor u + 2 nu AA^T, H=0. Contract each part
    # independently with ee^T grad G and (I-ee^T) grad G.
    def contract(xx, xy, yx, yy):
        r = (xx*ex + yx*ey)*dx + (xy*ex + yy*ey)*dy
        return r, xx*cx + yy*cy - r

    pr, pa = contract(-gx*ux, -gx*uy, -gy*ux, -gy*uy)
    diag, off = 2*NU*(m*m+k*k), 4*NU*m*k
    vr, va = contract(diag, off, off, diag)

    times = np.linspace(0, END, nt)
    values = []
    for t in times:
        a = np.exp(-2*NU*t)
        Z = a*a
        z = 1+Z
        f2 = C2*z**1.25/Z**0.25
        F = C1*z + f2
        Fp = -4*NU*Z*(C1 + 1.25*f2/z) + NU*f2
        bar = C1*2 + C2*2**1.25/Z**0.25
        bp = NU*(bar-2*C1)
        g = Z*g0
        lf = np.maximum(0, np.log((g+B)/(F+B)))
        L = np.maximum(0, np.log((g+B)/(bar+B)))
        d = np.log((bar+B)/(F+B))
        angular = NU*Z*turn/g0
        # Direct tensor route. No substitution of the exact q_F=0.
        q = Z**2*np.mean((a*pr+vr)*(g>F)/(g+B) + (a*pa+va)*lf/g)
        v = Fp*np.maximum(g-F, 0).mean()/(F+B)
        direct = q - v - 0.75*np.mean(angular*lf)
        # Reconstruct the density with sigma=u dot grad g and both masks.
        layer = NU*Z**2*rad/(g+B) + 0.25*lf*angular
        high = L*(a*Z*sig0) - bp*(g-bar)/(bar+B) + (d-3*L)*angular/4
        joint = np.where(g>bar, high, np.where(g>F, layer, 0)).mean()
        gap = np.mean((g+B)*(lf-L) - np.maximum(g-F, 0) + np.maximum(g-bar, 0))
        values.append([direct, joint, gap, q])
    vals = np.array(values)
    left, bulk = simpson(vals[:, :2], x=times, axis=0)
    boundary = vals[-1, 2]-vals[0, 2]
    right = bulk + boundary
    return np.array([left, right, abs(left-right), boundary, left-bulk,
                     simpson(vals[:, 3], x=times)])


if __name__ == "__main__":
    print("n nt direct reconstructed defect boundary without_boundary signed_q_integral")
    for n, nt, *expected in REFERENCE:
        actual = replay(n, nt)
        print(n, nt, *(f"{v:.12g}" for v in actual))
        # The defect column has five significant figures. An erroneous sign
        # on the boundary, or its omission, misses these by orders of magnitude.
        np.testing.assert_allclose(actual[:2], expected[:2], rtol=0, atol=5e-9)
        np.testing.assert_allclose(actual[2], expected[2], rtol=5e-5, atol=0)
        np.testing.assert_allclose(actual[5], 0, atol=1e-13)
    np.testing.assert_allclose(actual[3], 0.02040988, rtol=0, atol=5e-9)
