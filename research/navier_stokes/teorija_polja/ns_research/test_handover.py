"""Small executable controls. Full campaign replay is a separate read-only audit."""
from copy import deepcopy
from pathlib import Path
import tempfile
import unittest
import handover_run as campaign
from handover_run import audit, np, memory, balances, feedback, observe, particles, nemesis
from evolve import dns, run, WORST, library, initial
from pressure import zones, E
from fluid3d.simultaneous.flow import Mesh, Stage, norm, mv


class Handover(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.work=tempfile.TemporaryDirectory()
        cls.folder=Path(cls.work.name)
        cls.g=Mesh((24,)*3,[1.]*3)
        cls.a,cls.meta=dns.load_ic(WORST/'ic/opt09.npz',cls.g)
        cls.x=np.array(cls.meta['marker'])
        cls.state,cls.cloud=initial(cls.g,cls.a,cls.x,6)
        cls.nu=1e-4
        cls.stage=Stage(cls.g,cls.a,cls.nu)

    @classmethod
    def tearDownClass(cls):
        cls.work.cleanup()

    def test_native_rk_and_label_stages(self):
        g=self.g
        lib=library(self.folder)
        box=lib.create_grid(24,1.,self.nu,2)
        a=self.state.copy()
        x=self.cloud.copy()
        price=np.zeros(3)
        h=.001
        try:
            n=lib.advance(box,a.ctypes.data,x.ctypes.data,len(x),h,h,.55,price.ctypes.data)
        finally:
            lib.drop_grid(box)
        self.assertEqual(n,1)
        ref,xx,c=dns.rk(g,self.stage,self.x,h,True)
        np.testing.assert_allclose(a[:3],ref,atol=2e-15,rtol=0.)
        np.testing.assert_allclose(x[0],xx,atol=1e-14,rtol=0.)
        np.testing.assert_allclose(price,c,atol=1e-14,rtol=0.)
        def rhs(u):
            s=Stage(g,u[:3],self.nu)
            return np.vstack((s.R,-1j*observe.dot(g.k,g.hat(s.u*g.real(u[3])))))
        u=self.state
        k=rhs(u)
        l=rhs(u+h*k/2)
        m=rhs(u+h*l/2)
        r=rhs(u+h*m)
        self.assertLess(norm(a-u-h*(k+2*l+2*m+r)/6),3e-15)

    def test_equal_shells(self):
        fields=nemesis.generate(self.folder/'fields')
        self.assertEqual(len(fields),10)
        for ic in fields:
            z,_=dns.load_ic(ic,self.g)
            np.testing.assert_allclose(dns.moments(self.g,z),dns.moments(self.g,self.a),atol=2e-14,rtol=0.)

    def test_closure_and_tamper(self):
        d=observe.observe(self.g,self.state,self.cloud,self.cloud,self.nu)
        d['solve']={'Z':dns.moments(self.g,self.a)[1]}
        self.assertLess(audit.check_nodes([d]),1e-9)
        d['zone']['axes'][1,0,2]+=1.
        with self.assertRaises(ValueError):
            audit.check_nodes([d])

    def test_signed_pressure_reaction(self):
        d=balances.frame(self.g,self.state,self.cloud,self.nu)
        self.assertLess(audit.check_full(d),1e-7)
        self.assertGreater(abs(d['plus_2nu_T']),1e-4)
        self.assertLess(max(d['closure'].values()),1e-7)
        self.assertGreater(sum(d['reaction']['joint_volume']),0.)
        self.assertLess(d['terms']['pressure'].sum(),0.)
        self.assertLess(norm(d['diffusion_Z']+d['diffusion_Z'].T),1e-14)
        # Right-handed cyclic permutation of the velocity and the physical axes.
        u=self.stage.u[[1,2,0]].transpose(0,2,3,1)
        g=self.g
        s=Stage(g,g.project(g.hat(u)),self.nu)
        a=observe.moment(g,self.stage.w,g.curl(self.stage.R))
        b=observe.moment(g,s.w,g.curl(s.R))
        np.testing.assert_allclose(np.roll(a,(-1,-1),axis=(0,1)),b,atol=1e-11,rtol=0.)
        self.assertGreater(abs(E@a@E-np.diag(a)@(E*E)),.01)

    def test_memory_feedback(self):
        folder=self.folder/'birth'
        memory.run(folder,24,threads=1,step_count=2)
        d=np.load(folder/'002.npz')
        vals=d['u']
        self.assertTrue(norm(vals[4])>0 and norm(vals[5])>0)
        ref=balances.frame(self.g,vals,d['x'],self.nu)
        self.assertLess(audit.check_full(ref),1e-7)
        independent=feedback.evaluate(self.g,vals)
        self.assertLess(norm(independent['matrix']-ref['pressure']['history'][...,0]),1e-10)
        control=self.folder/'independent'
        run(control,WORST/'ic/opt09.npz',24,end=2,dt=.01,threads=1)
        saved=np.load(control/'002.npz')
        self.assertLess(norm(saved['u']-vals[:4]),2e-14)
        self.assertLess(norm(saved['x']-d['x']),2e-14)

    def test_no_reset_and_checkpoint(self):
        case=self.folder/'replay'
        def trial(n):
            return run(case,WORST/'ic/opt09.npz',24,end=n,threads=1)
        head=trial(1)
        later=trial(2)
        self.assertEqual(head,later[:2])
        self.assertEqual(trial(2),later)
        with (case/'001.npz').open('ab') as f:
            f.write(b'changed')
        with self.assertRaises(ValueError):
            trial(2)

    def test_material_weights(self):
        m,d=zones(np.linspace(-.2,1.3,1000))
        self.assertGreaterEqual(m.min(),0.)
        self.assertLess(norm(m.sum(0)-1),1e-15)
        self.assertLess(norm(d.sum(0)),1e-15)
        self.assertLess(np.cos(.6)**8,.24)
        self.assertEqual(audit.rational()['torque_cases'],361)

    def test_alias_exact_control(self):
        # The same exact Beltrami solution, one bad quadrature and one good one.
        out=[]
        for n in (13,24):
            m=6
            g=Mesh((n,)*3,[1.]*3,limit=np.array([m]*3))
            u=np.zeros((3,n,n,n))
            for k,e in [([m,m,0],[0,0,1]),([m,0,m],[0,1,0]),([0,m,m],[1,0,0])]:
                f=-np.cross(k,e)/np.linalg.norm(k)
                phase=np.einsum('i,i...->...',k,g.phase)
                u+=(np.reshape(e,(3,1,1,1))*np.cos(phase)+f[:,None,None,None]*np.sin(phase))/np.sqrt(3.)
            s=Stage(g,g.project(g.hat(u)),self.nu)
            self.assertLess(norm(s.N),1e-13)
            out.append(norm(g.project(s.adv)-s.N))
        self.assertGreater(out[0],.1)
        self.assertLess(out[1],1e-13)


if __name__=='__main__':
    unittest.main()
