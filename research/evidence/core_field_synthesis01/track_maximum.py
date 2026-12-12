"""Follow one local maximum in the three consecutive saved 256^3 snapshots.

Direct Fourier evaluation provides velocity/vorticity derivatives at arbitrary
points. Newton iteration follows the same nearby branch. This is a local audit.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import fft


def evaluate(modes, position, order):
    """Derivatives up to order two of a 3-vector from an unnormalized real FFT."""
    n = modes.shape[1]
    k = fft.fftfreq(n, 1/n)
    kz = fft.rfftfreq(n, 1/n)
    x = np.exp(1j*k*position[0])
    y = np.exp(1j*k*position[1])
    z = np.exp(1j*kz*position[2])
    weights = np.full(len(kz), 2.0)
    weights[0] = weights[-1] = 1.0
    values = {}
    for c in range(order+1):
        yz = np.einsum("axyz,z->axy", modes, z*weights*(1j*kz)**c, optimize=True)
        for b in range(order-c+1):
            xs = np.einsum("axy,y->ax", yz, y*(1j*k)**b, optimize=True)
            for a in range(order-b-c+1):
                values[a,b,c] = np.real(xs @ (x*(1j*k)**a))/n**3
    return values


def geometry(w_hat, point):
    values = evaluate(w_hat, point, 2)
    w = values[0,0,0]
    unit_indices = np.eye(3, dtype=int)
    grad = np.column_stack([values[tuple(e)] for e in unit_indices])
    squared = w@w
    g = w@grad/squared
    H = np.empty((3,3))
    for i in range(3):
        for j in range(3):
            H[i,j] = (grad[:,i]@grad[:,j] + w@values[tuple(unit_indices[i]+unit_indices[j])])/squared - 2*g[i]*g[j]
    return w, grad, g, H


def curl(modes, K):
    return np.stack([
        1j*(K[(i+1)%3]*modes[(i+2)%3] - K[(i+2)%3]*modes[(i+1)%3])
        for i in range(3)
    ])


def galerkinderivative(u_hat, w_hat, K, viscosity):
    n = u_hat.shape[1]
    u = fft.irfftn(u_hat, s=(n,n,n), axes=(-3,-2,-1), workers=4)
    w = fft.irfftn(w_hat, s=(n,n,n), axes=(-3,-2,-1), workers=4)
    rhs = np.empty_like(u_hat)
    for i in range(3):
        j,k = (i+1)%3, (i+2)%3
        rhs[i] = fft.rfftn(u[j]*w[k] - u[k]*w[j], workers=4)
    del u,w
    k2 = sum(v*v for v in K)
    safe = np.where(k2>0,k2,1)
    pressure = sum(K[i]*rhs[i] for i in range(3))/safe
    active = (abs(K[0])<n/3)&(abs(K[1])<n/3)&(abs(K[2])<n/3)
    for i in range(3):
        rhs[i] = (rhs[i]-K[i]*pressure)*active - viscosity*k2*u_hat[i]
    return curl(rhs,K)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    point = 2*np.pi*np.array([201.,187.,42.])/256
    nu=0.08
    rows=[]
    for step in (758,759,760):
        u_hat=np.load(args.input/f"state_{step:04d}.npy")
        n=u_hat.shape[1]
        k=fft.fftfreq(n,1/n)
        K=(k[:,None,None],k[None,:,None],fft.rfftfreq(n,1/n)[None,None,:])
        w_hat=curl(u_hat,K)
        initial=point.copy()
        for iteration in range(10):
            w,grad,g,H=geometry(w_hat,point)
            if np.linalg.norm(g)<1e-11:
                break
            correction=np.linalg.solve(H,g)
            if np.linalg.norm(correction)>4*2*np.pi/n:
                raise RuntimeError("Newton step would leave the nearby branch.")
            point-=correction
        if np.linalg.norm(g)>=1e-9 or np.linalg.eigvalsh(H).max()>=0:
            raise RuntimeError("Local maximum refinement did not converge.")
        if np.linalg.norm(point-initial)>4*2*np.pi/n:
            raise RuntimeError("Local maximum moved beyond the chosen matching radius.")
        v=evaluate(u_hat,point,1)
        A=np.column_stack([v[tuple(e)] for e in np.eye(3,dtype=int)])
        S=(A+A.T)/2
        w2=w@w
        alpha=float(w@S@w/w2)
        direction=nu*(np.sum(grad**2)/w2-g@g)
        curvature=float(-np.trace(H))
        gamma=alpha-direction
        wt=evaluate(galerkinderivative(u_hat,w_hat,K,nu),point,0)[0,0,0]
        eulerian_rate=float(w@wt/w2)
        material_rate=eulerian_rate+v[0,0,0]@g
        projection=material_rate-(gamma-nu*curvature+nu*(g@g))
        row=dict(t=step/1000,x=point[0],y=point[1],z=point[2],
                 amplitude=float(np.sqrt(w2)),K=curvature,gamma=gamma,
                 gamma_galerkin=gamma+projection,alpha=alpha,direction=direction,
                 q=nu*curvature/gamma,net_rate=material_rate,projection=projection,
                 gradient_norm=float(np.linalg.norm(g)),iterations=iteration,
                 displacement=float(np.linalg.norm(point-initial)),
                 kappa=float(np.sum(H*H)/curvature**2),
                 compression=float(np.sum(S*H)/curvature))
        rows.append(row)
        print(row,flush=True)
        del u_hat,w_hat
    with args.output.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    slope=(rows[2]["gamma_galerkin"]-rows[0]["gamma_galerkin"])/.002
    print("Central Gamma'/Gamma",slope/rows[1]["gamma_galerkin"],flush=True)
    print("Central K'",(rows[2]["K"]-rows[0]["K"])/.002,flush=True)


if __name__=="__main__":
    main()
