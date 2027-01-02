"""Small independent controls, including a real RK restart and oblique Fourier triads."""
import tempfile,unittest,sys,os
from pathlib import Path
import numpy as np
from concentration_certificate import certify
from concentration_audit import jet
sys.path.insert(0,str(Path(__file__).resolve().parents[4]/'runtime/core/integration/fluid3d/concentration'))
from geometry import Grid,observe,field,kernel,NU,ptr,ratios
from evolve import prepare,solve,sha,IC
from counter import rotations,test as coefficients
from campaign import needs_quarter
from shape import split
import pressure,renewal

class Concentration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.root=Path(cls.tmp.name)
        prepare(cls.root/'flow')
        cls.lib=kernel(cls.root)
        cls.ic=np.load(IC)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_constant(self):
        self.assertEqual(certify()['status'],'PASS')

    def test_complex_triads(self):
        rng=np.random.default_rng(16)
        for k in range(500):
            a,b=rng.normal(size=(2,3))
            if k%10==0:b=a*2
            S=[]
            for n in (a,b,-a-b):
                v=np.cross(n,rng.normal(size=3)+1j*rng.normal(size=3))
                x=np.outer(n,v)+np.outer(v,n)
                S.append(x/np.linalg.norm(x))
            self.assertLessEqual(abs(np.trace(S[0]@S[1]@S[2])),.5/np.sqrt(2)+1e-14)
        # Equality with one planar and two normal polarisations.
        ex,ey,ez=np.eye(3)
        def shear(x,y):return (np.outer(x,y)+np.outer(y,x))/np.sqrt(2)
        self.assertAlmostEqual(np.trace(shear(ex,ey)@shear(ey,ez)@shear(ez,ex)),.5/np.sqrt(2))

    def test_group_and_asymptotics(self):
        self.assertEqual(len(rotations()),24)
        v=coefficients(512,.01)
        self.assertGreater(v['compact_Cdd_over_C_lambda2'],0)
        self.assertGreater(v['compact_etadot_over_lambda'],0)
        self.assertAlmostEqual(v['periodic_euler']/1e-4,.05,delta=.0001)
        self.assertAlmostEqual(v['compact_Cdd_over_C_lambda2']/1e-4,v['second_limit'],delta=.0001)

    def test_tied_positive_and_rank(self):
        s=np.array([-2.,1.,1.,0.,0.,0.])
        out=np.zeros((2,11))
        self.lib.moments(1,ptr(s),ptr(s),1,ptr(out))
        d=ratios(out[0],out[1:],np.diag([0.,1.,2.]),[np.eye(3)])
        self.assertEqual(d['tied'],1)
        self.assertIsNone(d['rates']['strain']['C2'])
        self.assertIsNone(d['rates']['strain']['chi'])
        self.assertEqual(d['F'],0.)

    def test_signed_jets(self):
        # Oblique modes with no symmetry assumption. Compare the projected
        # tangent to a completely separate velocity RHS in rotational form.
        a=np.zeros((3,11,11,6),complex)
        i,j,k=self.ic['modes']
        valid=np.max(abs(self.ic['modes']),axis=0)<=5
        a[:,i[valid]+5,j[valid]+5,k[valid]]=self.ic['a'][:,valid]
        g=Grid(a,32)
        d=observe(g,self.lib)
        jet(dict(d,zones={}))
        vel,vor=[np.stack([g.real(b) for b in y]) for y in (a,g.spin)]
        F=np.stack([g.hat(x) for x in np.cross(vel,vor,axis=0)])
        pressure=sum(k*b for k,b in zip(g.k,F))/np.maximum(g.q,1)
        R=F-np.stack([k*pressure for k in g.k])-NU*g.q*a
        eps=1.e-6
        plus,minus=[observe(Grid(a+h*R,32),self.lib) for h in (eps,-eps)]
        for name in ('Z','I','T','H','K','C','C2','eta','chi','F'):
            np.testing.assert_allclose((np.asarray(plus[name])-minus[name])/(2*eps),
                    d['rates']['projected'][name],rtol=3e-5,atol=2e-6)
        d['rates']['pressure']['K'][0,0]+=1
        with self.assertRaises(ValueError):jet(dict(d,zones={}))

    def test_restart(self):
        folder=self.root/'flow'
        solve(folder,16,1)
        run=folder/'N16x1'
        trace=(run/'trace').read_text()
        files=sorted(run.glob('state*.bin'))
        self.assertIn('COMPLETE',trace)
        final=field(files[-1])
        half=len(files)//2
        lines=[s for s in trace.splitlines() if s.startswith('DYAD ')]
        (run/'trace').write_text('\n'.join(lines[:half])+'\n')
        for path in files[half:]:path.unlink()
        solve(folder,16,1)
        resumed=field(sorted(run.glob('state*.bin'))[-1])
        self.assertAlmostEqual(final[0],resumed[0],places=8)
        np.testing.assert_allclose(final[2],resumed[2],atol=5e-8)
        np.testing.assert_allclose(final[3],resumed[3],atol=5e-7)
        info=split(files[0])
        self.assertGreaterEqual(np.linalg.eigvalsh(info['Hgeom'])[0],0.)

    def test_material_gram(self):
        folder=self.root/'flow'
        solve(folder,16,1)
        path=sorted((folder/'N16x1').glob('state*.bin'))[2]
        t,n,a,_=field(path)
        j=observe(Grid(a),self.lib)
        j.update(N=n,t=t,field_sha=sha(path.read_bytes()))
        p=pressure.split(path,j)
        self.assertAlmostEqual(sum(p['eta_iso'].values()),0)
        self.assertGreater(p['eta_dev']['strain'],0)
        g=renewal.norm(self.root,path,j)
        self.assertLessEqual(g['L2'],g['gram'][-1,-1])
        self.assertGreaterEqual(g['L2'],0)
        self.assertAlmostEqual(g['gram'][0,0],1.)
        with self.assertRaises(ValueError):
            pressure.split(path,dict(j,field_sha='invalid'))

    def test_gate(self):
        def probe(x):
            return [dict(t=1,event=1,C=1,F=.5,eta=.2,chi=.2,rates={'projected':{'logC':x}})]
        self.assertFalse(needs_quarter(probe(1.),probe(1.00001)))
        self.assertTrue(needs_quarter(probe(-.00001),probe(.00001)))

if __name__=='__main__':unittest.main()
