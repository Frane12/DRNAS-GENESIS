"""Small regressions independent of the stored K5 trajectories."""
from pathlib import Path
import tempfile
import unittest
import sys
import miller_audit
sys.path.insert(0,str(Path(__file__).resolve().parents[4]/'runtime/core/integration/fluid3d/jojo_miller'))
from discovery import envelope,chain,describe
from physics import (np,node,Stage,Mesh,dns,WORST,norm,matrix,zones,dot,measure)
from evolve import initial,run
from axes import rotation_gate
import observe
from scipy.linalg import eigh


def drivers(B,H):
    out=np.zeros((5,2,3,3))
    out[0]=[B,H]
    return out


class Unified(unittest.TestCase):
    def test_oblique_gate(self):
        from axes import oblique
        B=-np.eye(3)
        B[0,1]=B[1,0]=2.
        a=oblique(np.diag([1.,4.,9.])/6,B)
        self.assertAlmostEqual(a['rho'],2.)
        # Rotating inside a repeated block cannot create a spurious threshold.
        self.assertEqual(oblique(np.diag([1.,1.,9.]),B)['status'],'OPEN_BLOCK')

    def test_miller_block(self):
        from miller import minimum
        C=np.diag([2.,2.,3.])
        D=np.zeros((4,3,3))
        D[0,0,2]=D[0,2,0]=4.
        D[1]=-D[0]
        a=minimum(C,np.eye(3),D,D*0)
        self.assertEqual(a['block'],2)
        np.testing.assert_array_equal(a['R'],np.zeros((2,2)))
        self.assertAlmostEqual(a['gram'][0,1,0,0],-8.)
        self.assertEqual(minimum(C,np.diag([0.,1.,2.]),D,D*0)['status'],'REFINE')

    def test_double_generalized_eigenvalue(self):
        G=np.diag([2.,3.,1.])
        B=np.diag([4.,6.,-1.])
        H=np.array([[4.,3.,-1.],[3.,5.,1.],[-1.,1.,0.]])
        a=envelope(G,B,H,drivers(B,H))
        self.assertEqual(a['block'],2)
        np.testing.assert_allclose(a['motion']['projector'],np.diag([1.,1.,0.]),atol=2e-15)
        eps=1e-6
        right=(eigh(B+eps*H,G+eps*B)[0][-1]-2)/eps
        self.assertAlmostEqual(right,a['slope_block'][-1],places=4)
        self.assertEqual(envelope(np.diag([0,1,1]),B,H,drivers(B,H))['status'],'REFINE')

    def test_whole_principal_block(self):
        g=np.diag([1.,3.,3.])
        b=np.array([[1.,2.,3.],[2.,1.,0.],[3.,0.,1.]])
        a=envelope(g,b,-g,drivers(b,-g))
        self.assertEqual(a['principal']['block'],2)
        np.testing.assert_allclose(a['principal']['curvature'],[-3.,10.],atol=1e-12)

    def test_cross_cancellation(self):
        G=np.eye(3)
        B=np.diag([1.,2.,3.])
        R=drivers(B,np.eye(3))
        R[0,1,0,2]=R[0,1,2,0]=4
        R[1,1,0,2]=R[1,1,2,0]=-4
        a=envelope(G,B,np.eye(3),R)
        self.assertEqual(a['motion']['speed2'],0)
        self.assertEqual(a['motion']['cross'],-8)

    def test_jet_and_primitive(self):
        g=Mesh((24,)*3,[1.]*3)
        a,m=dns.load_ic(WORST/'ic/opt09.npz',g)
        u,x=initial(g,a,np.array(m['marker']),5)
        d=node(g,u,x,x,.0001,None)
        d['t']=0
        z=observe.observe(g,u,x,x,.0001)['zone']
        ch={k:z[k] for k in ('radial','turn','stretch','visc','projection','mask','quadrature')}
        v=describe(d)
        v['rotation_gate']=rotation_gate(d['G'],d['B'],v['axes'],ch)
        self.assertLess(miller_audit.check_node(dict(raw=d,view=v,channels=ch)),1e-7)
        # Differentiate the first jet along the true RHS, with the *advective*
        # velocity equation. No finite differences enter the production ledger.
        def first(state):
            st=Stage(g,state[:3],.0001)
            f=g.real(state[3])
            mu,dm=zones(f)
            ft=-1j*dot(g.k,g.hat(st.u*f))
            R=g.project(st.adv)-.0001*g.q*st.a
            return np.vstack([R,ft]),matrix(mu,st.omega,g.real(g.curl(R)))+matrix(dm*g.real(ft),st.omega,st.omega)/2
        du,B=first(u)
        self.assertLess(norm(B-d['B']),1e-11)
        h=2e-7
        derivative=(first(u+h*du)[1]-first(u-h*du)[1])/(2*h)
        self.assertLess(norm(derivative-d['H'])/norm(d['H']),5e-7)
        d['band']['self'][0,0]+=1
        with self.assertRaises(ValueError):
            miller_audit.check_node(dict(raw=d,view=v,channels=ch))

    def test_boundary_and_local_only(self):
        rows=[dict(t=i,rate=[-1,b,3],axes=[dict(relative=x) for x in (a,1,1)],
                   spectral=dict(G=z,rate=1,boundary=j))
              for i,(a,b,z,j) in enumerate([(1,-1,1,0),(-1,-1,2,0),(1,-1,3,0),
                                           (1,1,4,0),(1,1,6,3),(1,1,7,0)])]
        self.assertTrue(all(x['indices'][-1] is None for x in chain(rows[:5])[0]))
        self.assertEqual(chain(rows)[0][0]['indices'],[1,2,3,5])

    def test_checkpoint(self):
        with tempfile.TemporaryDirectory() as loc:
            a=Path(loc)
            run(a/'fields',WORST/'ic/opt09.npz',24,end=1,threads=1,cloud=5)
            measure(a/'fields',a/'nodes',1)
            p=a/'nodes/000.json.gz'
            stamp=p.stat().st_mtime_ns
            measure(a/'fields',a/'nodes')
            self.assertEqual(p.stat().st_mtime_ns,stamp)
            with (a/'fields/001.npz').open('ab') as stream:
                stream.write(b'!')
            with self.assertRaises(ValueError):
                measure(a/'fields',a/'nodes')


if __name__=='__main__':
    unittest.main()
