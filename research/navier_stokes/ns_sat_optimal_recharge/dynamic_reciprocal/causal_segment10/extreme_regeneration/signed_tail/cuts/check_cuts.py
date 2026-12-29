"""Regression tests for the deposited prefixes and the cut-dependent envelope."""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


def check_tables():
    all_rows = read('prefixes.csv')
    common = read('common.csv')
    assert len(all_rows)==1537 and len(common)==123
    for n, nt in ((96,201),(192,241),(384,321)):
        for mode in ('native','early','late'):
            rows = [r for r in all_rows if r['n']==str(n) and r['series']==mode]
            assert len(rows)==(nt if mode=='native' else 129)
            def v(k):
                return np.array([float(r[k]) for r in rows])
            assert np.all(np.diff(v('T'))>0)
            assert np.all(np.diff(v('Z'))<0)
            assert np.all(np.diff(v('I_R'))<0)
            assert np.all(np.diff(v('I_R_plus_edge'))<0)
            assert np.all(np.diff(v('remainder7_const'))<0)
            assert np.all(np.diff(v('remainder7_kappa'))<0)
            np.testing.assert_allclose(v('change5'),v('terminal_edge'),rtol=0,atol=2e-16)
            np.testing.assert_allclose(v('residual5'),v('lhs5')-v('rhs5'),rtol=0,atol=2e-16)
            np.testing.assert_allclose(v('I_R')+v('P_m'),v('int_K'),rtol=0,atol=2e-16)
            np.testing.assert_allclose(v('rhs6')+v('residual6'),v('I_R'),rtol=0,atol=2e-16)
            np.testing.assert_allclose(v('rhs6'),v('initial_gapCF')+v('remainder7_const')
                                       -v('edge'),rtol=0,atol=2e-16)
            np.testing.assert_allclose(v('remainder7_kappa'),-v('nu2_S_per_kappa'))
            if mode=='native':
                assert rows[::(nt-1)//40]==[r for r in common if r['n']==str(n)]
            if mode=='early':
                assert max(v('I_R'))==max(v('I_R_plus_edge'))==0


def theta(v, X):
    return np.log1p(np.sqrt(v**3/(X**0.4*(1+min(v,X**0.2)))))/(1+np.log(X))


def storage(y, X):
    return quad(lambda l: theta(np.exp(l),X), np.log(y), np.log(X),
                points=[.2*np.log(X)])[0]


def check_envelope():
    # Scalar piecewise log-linear stress history, no physical dynamics claimed.
    # Includes incomplete returns, contacts, plateaus, repeated extrema and
    # starts inside a trough. Test all subintervals including singleton cuts.
    y = np.array([1.,2.,.4,1.3,1.3,.3,1.9,1.5,2.,4.,.2,2.,2.,.5,1.6,.01,6.,3.])
    X = np.maximum.accumulate(y)
    for i in range(len(y)):
        for j in range(i,len(y)):
            suffix = np.maximum.accumulate(y[i:j+1][::-1])[::-1]
            paid = 0.
            length = 0.
            for k in range(i,j):
                # On a descending segment, only the part above every later
                # height belongs to D_T. A later ascent may erase all of it.
                floor = suffix[k+1-i]
                if y[k]>floor:
                    assert X[k]==X[j]
                    paid += storage(floor,X[k])-storage(y[k],X[k])
                    length += np.log(y[k]/floor)
            b = storage(suffix[0],X[j])-storage(y[i],X[i])
            assert b<=1e-12
            np.testing.assert_allclose(length,np.log(suffix[0]/y[j]),atol=2e-12)
            np.testing.assert_allclose(storage(y[j],X[j])-storage(y[i],X[i]),
                                       paid+b,atol=2e-12)


if __name__=='__main__':
    check_tables()
    check_envelope()
    print('Prefix tables, signs, maxima and all 171 scalar cut intervals passed.')
