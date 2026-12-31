"""Diagnostic for the original periodic 49 probes. Times are tau=nu*t.
Run from this directory with OPENBLAS_NUM_THREADS=1 python uniform_check.py.
The continuum proof does not use this Fourier truncation or quadrature.
"""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.sparse import csr_matrix
from scipy.fft import fft2, ifft2

NU = .02
C0 = 2*(149/25-269/300)*NU**2
TERMINALS = (7., 9., 13., 17.)


def run(K, n, tol):
    k = np.arange(-K, K+1)
    x, y = [z.ravel() for z in np.meshgrid(k, k, indexing='ij')]
    kk = x*x+y*y
    dim = len(kk)
    M = 16*K+1  # exact spatial means for the projected polynomials
    i, j, v = [], [], []
    for h, (a, b) in enumerate(zip(x, y)):
        for dx, dy, z in ((0,-1,a), (0,1,-a), (-1,0,b), (1,0,-b)):
            if max(abs(a+dx), abs(b+dy)) <= K:
                i.append(h)
                j.append(h+(2*K+1)*dx+dy)
                v.append(z/2)
    D = csr_matrix((v, (i, j)), shape=(dim, dim))
    assert (D+D.T).nnz == 0

    def ft(f):
        return fft2(f, norm='forward')[..., x%M, y%M]

    def real(f):
        buf = np.zeros((*f.shape[:-1], M, M), complex)
        buf[..., x%M, y%M] = f
        return ifft2(buf, norm='forward').real

    def evolve(f, start, end, reverse=False, times=None):
        # Scaled propagation on the mean-zero modes. The local parameter
        # increases both for K and for its adjoint, even when time reverses.
        length = end-start

        def rhs(s, a):
            tau = end-s if reverse else start+s
            q = np.exp(-tau)/NU
            return (1-kk)*a+(q if reverse else -q)*(D@a)

        f = f.copy()
        f[kk == 0] = 0.
        sol = solve_ivp(rhs, (0., length), f, method='DOP853',
                        rtol=tol, atol=tol*1e-3, t_eval=times)
        assert sol.success
        return sol.y.T if times is not None else sol.y[:, -1]

    def gradient(f):
        return (x*f[0]+y*f[1])/np.sqrt(np.maximum(kk, 1))

    def corr(a):
        return abs(a@W)/(np.linalg.norm(a)*np.linalg.norm(W))

    X, Y = np.meshgrid(*([2*np.pi*np.arange(M)/M]*2), indexing='ij')
    V = np.array([np.sin(Y), np.sin(X)])
    W = gradient(ft([np.sin(X)*np.cos(Y), np.sin(Y)*np.cos(X)]).imag)
    assert abs(W@W-.5) < 1.e-12
    Vhat = ft(V).imag
    z0 = ft(np.cos(X)+np.cos(Y)-np.cos(X+Y)).real
    times = np.linspace(4., 5., n+1)
    z = evolve(z0, 0., TERMINALS[-1], times=np.r_[times, TERMINALS])
    out = []
    for T, zend in zip(TERMINALS, z[n+1:]):
        samples = []
        for t, zt in zip(times, z[:n+1]):
            L = T-t
            # R is exp(L) K on mean-zero data. The vertical component
            # solves the passive equation, so R z(t) = z(T).
            r1 = evolve(Vhat[0], t, T)
            rz = real(zend)
            r = real(1j*r1)
            r2 = r*r+r.T*r.T+rz*rz
            h = ft(r**3).imag
            hstar = evolve(h, t, T, reverse=True)
            central = gradient([hstar, np.zeros_like(hstar)])
            # Independent check of the adjoint convention using W_1.
            w1 = ft(np.sin(X)*np.cos(Y)).imag
            error = abs(hstar@w1-h@evolve(w1, t, T))
            q = np.exp(-t)
            norm2 = np.sum(V**2, axis=0)+real(zt)**2
            direct = q**3*gradient(ft(V*norm2).imag)
            F = (q**4*np.mean(norm2**2)-np.exp(-4*T)*np.mean(r2**2))/4
            F += C0*q*q*(1+kk@(zt**2))
            assert F > 0
            # The common F/nu factor cancels from eta^2 / d0^2.
            upper = 2*np.mean(r2**3)
            for p, count in ((4, 8), (6, 15), (8, 24)):
                upper += count*p*p*np.exp(-(2*p-8)*T)*np.mean(r2**(p-1))
            ratio = np.exp(-2*L-6*T)*upper/(direct@direct/2)
            cd, ch = corr(direct), corr(central)
            paid = max(0., ch*ch-(cd+np.sqrt(ratio))**2)*q**4/(2*F)
            samples.append((ratio, cd, ch, paid, error))
        ratios, cd, ch, paid, error = np.array(samples).T
        xcut = 2*max(ratios)
        assert 0 < xcut < 1 and max(error) < 1.e-6
        mass = simpson(paid, x=times)
        out.append(dict(tau_terminal=T, max_direct_cos=float(max(cd)),
                        min_central_cos=float(min(ch)), max_adjoint_error=float(max(error)),
                        x=float(xcut), mass=float(mass), product=float(mass*np.log(1/xcut))))
        print(K, n, out[-1], flush=True)
    return dict(K=K, intervals=n, tol=tol, rows=out)


if __name__ == '__main__':
    data = [run(*args) for args in [(8, 8, 1e-8), (12, 16, 1e-9), (16, 32, 1e-10)]]
    Path(__file__).with_name('uniform_results.json').write_text(json.dumps(data, indent=2)+'\n')
