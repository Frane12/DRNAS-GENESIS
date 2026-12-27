"""Compare two actual geometric-check.json outputs at common accepted anchors."""
import json,sys
def get(path):
 x=json.load(open(path)); return {round(r['t'],10):r for r in x['signed_stock'] if r['eligible']}
a,b=map(get,sys.argv[1:]); t=sorted(a.keys()&b.keys())
columns=('raw_B','record_multiplier','Bstock','physical_normalized_rate','record_normalizer',
         'magnitude_heat','direction_heat','pressure','mixed_C','projected_physical_rate')
print(json.dumps(dict(times=t,last_common=t[-1] if t else None,
 max_abs={k:max(abs(a[s][k]-b[s][k]) for s in t) for k in columns} if t else {},
 context='Only common individually tail-eligible observed anchors; no interpolation'),indent=2))
