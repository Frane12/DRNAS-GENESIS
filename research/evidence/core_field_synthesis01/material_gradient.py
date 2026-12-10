"""Evolve the Eulerian gradient of normalized material shape along particles.

Inputs share leading batch dimensions. A[i,j]=partial_j u_i and
velocity_hessian[i,j,k]=partial_k partial_j u_i.
G[i,j,k]=partial_k B[i,j].

Run this file to verify the replacement diagnostic on exact viscous shear.
"""
import json
from pathlib import Path

import numpy as np


def shape_gradient_rhs(B, G, A, velocity_hessian):
    S = (A + A.swapaxes(-1, -2))/2
    sb = np.einsum('...ij,...ij->...', S, B)
    Bdot = A@B + B@A.swapaxes(-1, -2) - 2*sb[..., None, None]*B
    Gdot = np.empty_like(G)
    for k in range(3):
        Ak = velocity_hessian[..., :, :, k]
        Sk = (Ak + Ak.swapaxes(-1, -2))/2
        X = G[..., :, :, k]
        source = Ak@B + B@Ak.swapaxes(-1, -2)
        source -= 2*np.einsum('...ij,...ij->...', Sk, B)[..., None, None]*B
        local = A@X + X@A.swapaxes(-1, -2)
        local -= 2*np.einsum('...ij,...ij->...', S, X)[..., None, None]*B
        local -= 2*sb[..., None, None]*X
        transport = np.einsum('...ijl,...l->...ij', G, A[..., :, k])
        Gdot[..., :, :, k] = source + local - transport
    return Bdot, Gdot


def exact_shear(t, y, nu):
    h = -np.expm1(-nu*t)/nu
    F = np.broadcast_to(np.eye(3), (len(y),3,3)).copy()
    F[:,0,1] = h*np.cos(y)
    Fy = np.zeros_like(F)
    Fy[:,0,1] = -h*np.sin(y)
    C = F@F.transpose(0,2,1)
    Cy = Fy@F.transpose(0,2,1) + F@Fy.transpose(0,2,1)
    trace = np.trace(C,axis1=1,axis2=2)
    trace_y = np.trace(Cy,axis1=1,axis2=2)
    B = C/trace[:,None,None]
    G = np.zeros((*B.shape,3))
    G[:,:,:,1] = Cy/trace[:,None,None] - C*trace_y[:,None,None]/trace[:,None,None]**2
    return B,G


def run_control(nu, step):
    y=np.array([0.0,0.2,0.8,np.pi/2,2.1])
    B,G=exact_shear(0,y,nu)
    def rhs(t,b,g):
        A=np.zeros_like(b)
        H=np.zeros_like(g)
        A[:,0,1]=np.exp(-nu*t)*np.cos(y)
        H[:,0,1,1]=-np.exp(-nu*t)*np.sin(y)
        return shape_gradient_rhs(b,g,A,H)
    end=1.5
    steps=round(end/step)
    step=end/steps
    for j in range(steps):
        t=j*step
        b1,g1=rhs(t,B,G)
        b2,g2=rhs(t+step/2,B+step*b1/2,G+step*g1/2)
        b3,g3=rhs(t+step/2,B+step*b2/2,G+step*g2/2)
        b4,g4=rhs(t+step,B+step*b3,G+step*g3)
        B+=step*(b1+2*b2+2*b3+b4)/6
        G+=step*(g1+2*g2+2*g3+g4)/6
    exact_B,exact_G=exact_shear(end,y,nu)
    error_B=float(np.max(abs(B-exact_B)))
    error_G=float(np.max(abs(G-exact_G)))
    np.testing.assert_allclose(B,exact_B,atol=2e-8,rtol=0)
    np.testing.assert_allclose(G,exact_G,atol=2e-8,rtol=0)
    np.testing.assert_allclose(np.trace(G,axis1=1,axis2=2),0,atol=2e-12,rtol=0)
    # At y=pi/2 the strain vanishes while the shape gradient is positive.
    h=-np.expm1(-nu*end)/nu
    np.testing.assert_allclose(np.sum(G[3]**2),2*h*h/9,atol=2e-12,rtol=0)
    return dict(nu=nu,dt=step,max_B_error=error_B,max_gradient_error=error_G)


if __name__=='__main__':
    results=[run_control(nu,dt) for nu in (.02,.04,.08) for dt in (.02,.01)]
    for pair in range(0,len(results),2):
        assert results[pair+1]['max_gradient_error'] < results[pair]['max_gradient_error']/10
    output=Path(__file__).parent/'results'/'material_gradient_controls.json'
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))
