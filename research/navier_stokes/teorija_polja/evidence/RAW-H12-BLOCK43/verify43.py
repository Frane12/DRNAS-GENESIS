"""Cross-check selected sparse cubics against full convolution and the archived cell records."""
from lap44 import *
def verify(key):
    at,s=modes(key)
    original=load_original(key)
    targets=(21,24,36) if key in ('swap','early') else (21,22,23,24,25)
    end=None
    for j,p in enumerate(rebuild(key,max(targets)+1),1):
        if end is not None:assert end==p[0]
        if j not in targets:
            end=None
            continue
        assert j>at
        full,raw,end=prev.polynomial(p[0],s,h,nu)
        assert p==full
        z,u=record(p,prev.resbox(p,raw,h,nu),s)
        assert z==lift(original['cells'][j-1])
        rates=original['rates'][j-1]
        assert list(map(F,rates['M']))==u['M'] and F(rates['dual'])==u['dual']
        assert list(map(F,rates['zmax']))==[interval(slice_poly(u['dz'],i,16))[1] for i in range(16)]
        print('VERIFIED',key,j,z['outputs'],flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    import fast
    fast.enable()
    for key in sys.argv[1:] or ['swap','early','late','deep']:verify(key)
