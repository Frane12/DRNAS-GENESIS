"""Causal Simpson prefixes of the §5 periodic field and its extra R and A tests.

Run from any directory with Python 3, NumPy and SciPy. No field data required.
No constants from a putative R^3 bound are assigned numerical values.
"""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad, simpson

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from periodic_check import NU, B, C1, C2, END, REFERENCE

# Full tensor replay terminals, ordered as left, right, boundary, omitted residual.
ORIGINAL = {
    96: [-.0143206652349, -.0144444988829, .0204099345248, .0205337681727],
    192: [-.0143206834102, -.0143359080565, .0204098681271, .0204250927734],
    384: [-.0143210125488, -.0143225626731, .0204098797274, .0204114298517],
}


def field(n):
    x = (np.arange(n)[:, None]+.37)*(2*np.pi/n)
    y = (np.arange(n)[None, :]+.19)*(2*np.pi/n)
    u, v = np.sin(x)*np.cos(y), -np.cos(x)*np.sin(y)
    h, k = np.cos(x)*np.cos(y), np.sin(x)*np.sin(y)
    gx, gy = np.sin(2*x)/2, np.sin(2*y)/2
    g0 = np.hypot(gx, gy)
    ex, ey = gx/g0, gy/g0
    cx, cy = np.cos(2*x), np.cos(2*y)
    dx, dy = ex*cx, ey*cy
    rad = dx**2 + dy**2
    turn = (ey*cx)**2 + (ex*cy)**2
    sig0 = u*dx + v*dy

    def contract(xx, xy, yx, yy):
        r = (xx*ex+yx*ey)*dx + (xy*ex+yy*ey)*dy
        return r, xx*cx + yy*cy - r

    pr, pa = contract(-gx*u, -gx*v, -gy*u, -gy*v)
    diag, off = 2*NU*(h*h+k*k), 4*NU*h*k
    vr, va = contract(diag, off, off, diag)

    def evaluate(t):
        a = np.exp(-2*NU*t)
        Z = a*a
        z = 1+Z
        f2 = C2*z**1.25/Z**.25
        F = C1*z + f2
        Fp = -4*NU*Z*(C1 + 1.25*f2/z) + NU*f2
        bar = C1*2 + C2*2**1.25/Z**.25
        bp = NU*(bar-2*C1)
        C = C1*2+C2/Z**.25
        Cp = NU*(C-2*C1)
        if not (Fp < 0 and C < F <= bar and Z <= 1):
            raise ValueError("outside the audited branch")
        g = Z*g0
        sigma = a*Z*sig0
        N = NU*Z*turn/g0
        dr = NU*Z**2*rad/(g+B)
        posF, posC, posbar = [np.maximum(g-f, 0) for f in (F,C,bar)]
        lf, lc, L = [np.maximum(0, np.log((g+B)/(f+B))) for f in (F,C,bar)]
        d = np.log((bar+B)/(F+B))
        q = Z**2*np.mean((a*pr+vr)*(g>F)/(g+B) + (a*pa+va)*lf/g)
        vF = Fp*posF.mean()/(B+F)
        direct = q-vF-.75*np.mean(N*lf)
        layer = dr+.25*lf*N
        high = L*sigma - bp*(g-bar)/(bar+B) + (d-3*L)*N/4
        K = np.where(g>bar, high, np.where(g>F, layer, 0))
        delta = np.mean((g+B)*(lf-L)-posF+posbar)
        # Extra tests. The pointwise clip must precede the spatial mean.
        m = np.minimum(np.maximum(K, 0), NU*np.sqrt(2)*g**1.5/np.sqrt(Z))
        gapCF = np.mean((g+B)*(lc-lf)-posC+posF)
        vC = Cp*posC.mean()/(B+C)
        dCF = np.mean(dr*((g>C)&(g<=F)) + .25*(lc-lf)*N)
        qC = np.mean(lc*sigma)
        A0 = qC-.75*np.mean(N*lc)-vC-dCF
        # nu^2 S(T) / kappa. X=1, y=Z. Differentiate independently below.
        def theta(y):
            return np.log1p(np.sqrt(y**3/(1+y)))
        storage = NU**2*quad(lambda y: theta(y)/y, Z, 1., epsabs=1e-14)[0]
        if not (A0 < 0 and abs(qC) < 1e-13):
            raise ValueError("unexpected sign or tensor symmetry")
        return (Z,F,bar,C,delta,gapCF,storage,direct,K.mean(),m.mean(),
                (K-m).mean(),A0,4*NU**3*theta(Z),q)
    return evaluate


def prefixes(n, nt, window, times, evaluate):
    samples = np.array([evaluate(t) for t in times])
    out = []
    for i, t in enumerate(times):
        # No sample later than t is read by this quadrature. With two points
        # use the trapezoid, with odd interval count use SciPy's end correction.
        vals = samples[:i+1, 7:]
        acc = simpson(vals, x=times[:i+1], axis=0) if i else np.zeros(7)
        left, bulk, pm, ir, intA0, intSp, intq = acc
        Z,F,bar,C,delta,gap,store = samples[i, :7]
        end0 = -samples[0,4]
        edge = end0+delta
        right = bulk+edge
        err = left-right
        omit = left-bulk
        # The analogue of (7) before the off-record correction is
        # remainder7_const + kappa * remainder7_kappa. The initial gap
        # gapCF(0) is kept separately. Pi=0 because A<0 for all kappa>0.
        rem = intA0-gap-pm
        rhs6 = samples[0,5]+rem-edge  # exact cancellation of kappa * store
        out.append(dict(n=n,series=window,i=i,T=t,Z=Z,F=F,Fbar=bar,C=C,
            initial_edge=end0,terminal_edge=delta,edge=edge,
            int_K=bulk,lhs5=left,rhs5=right,residual5=err,abs5=abs(err),
            omitted5=omit,change5=omit-err,int_qF=intq,P_m=pm,I_R=ir,
            I_R_plus_edge=ir+edge,A_const_integral=intA0,A_kappa_integral=-store,
            nu2_S_per_kappa=store,storage_check=intSp-store,Pi_integral=0.,
            initial_gapCF=samples[0,5],terminal_gapCF=gap,
            remainder7_const=rem,remainder7_kappa=-store,
            rhs6=rhs6,residual6=ir-rhs6,
            rate_direct=samples[i,7],rate_K=samples[i,8],rate_R=samples[i,10]))
    return out


def checks(records):
    def col(rows, name):
        return np.array([r[name] for r in rows])
    common = []
    for n, nt, *_ in REFERENCE:
        for window in ('native','early','late'):
            rows = [r for r in records if r['n']==n and r['series']==window]
            if window == 'native':
                assert len(rows)==nt
                np.testing.assert_allclose([rows[-1][k] for k in
                    ('lhs5','rhs5','edge','omitted5')], ORIGINAL[n], rtol=0,atol=6e-14)
                common.append(rows[::(nt-1)//40])
            for key in ('I_R','I_R_plus_edge','edge','rhs5','lhs5','int_K','abs5'):
                v = col(rows,key)
                print(n,window,key,'maximum',v.argmax(),rows[v.argmax()]['T'],
                      v.max(),'last',v[-1])
            np.testing.assert_allclose(col(rows,'change5'), col(rows,'edge'),atol=2e-16,rtol=0)
            np.testing.assert_allclose(col(rows,'I_R')+col(rows,'P_m'),col(rows,'int_K'),
                                       atol=1e-15,rtol=0)
            assert np.max(abs(col(rows,'storage_check'))) < 1e-12
            assert np.max(abs(col(rows,'int_qF'))) < 1e-13
            assert np.max(col(rows,'rate_R'))<0
    for lane in common:
        np.testing.assert_allclose(col(lane,'T'), np.linspace(0,END,41),atol=1e-15,rtol=0)
    for k in ('I_R','I_R_plus_edge','edge','int_K','lhs5','rhs5','residual5','residual6','P_m'):
        vals = np.stack([col(lane,k) for lane in common])
        print(k,'max spread',np.max(np.ptp(vals,axis=0)),
              'max 192-384', np.max(np.abs(vals[1]-vals[2])))
    for n, *_ in REFERENCE:
        print(n,[(r['T'],r['I_R']) for r in records if r['n']==n and
                 r['series']=='native' and r['i'] in (0,1)])
    return common


def write_csv(path, rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run():
    rows = []
    # The native sweep is untouched. Independent common refinements at
    # either endpoint use the same start time t0=0 and the same analytic field.
    for n,nt,*_ in REFERENCE:
        evaluate = field(n)
        times = np.linspace(0,END,nt)
        rows.extend(prefixes(n,nt,'native',times,evaluate))
        rows.extend(prefixes(n,nt,'early',np.linspace(0,END/40,129),evaluate))
        # Keep the native history up to END-END/40, then use a fine suffix.
        cut = (nt-1)*39//40
        tail = np.linspace(times[cut],END,129)
        full = np.r_[times[:cut],tail]
        # Recompute the unmodified prefix when replaying the suffix.
        replay = prefixes(n,nt,'late',full,evaluate)
        rows.extend(replay[cut:])
        print('completed',n,flush=True)
    common = checks(rows)
    write_csv(HERE/'prefixes.csv',rows)
    write_csv(HERE/'common.csv',[r for group in zip(*common) for r in group])

if __name__ == '__main__':
    run()
