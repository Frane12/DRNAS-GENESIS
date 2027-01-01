import zipfile,json,numpy as np,hashlib,sys
def audit(path):
 z=zipfile.ZipFile(path);out={'source_sha256':hashlib.sha256(open(path,'rb').read()).hexdigest(),'checks':{}}
 for fname in z.namelist():
  if not fname.endswith('_rows.json'):continue
  rows=json.loads(z.read(fname)); rows=rows if isinstance(rows,list) else rows.get('rows',[])
  if not rows or 'zone_fgram' not in rows[0]:continue
  G=np.array([r['zone_fgram'] for r in rows]);M=np.array([r['zone_pressure_mat'] for r in rows]);P=np.array([r['zone_P'] for r in rows]);fw=np.array([r['fw2'] for r in rows]);Pfull=np.array([r['P_full'] for r in rows])
  out['checks'][fname]={'rows':len(rows),'max_gram_sym':float(np.max(abs(G-G.swapaxes(-1,-2)))),'min_gram_eig':float(np.min(np.linalg.eigvalsh(G))),'gram_scale':float(np.max(abs(G))),'max_gram_sum_err':float(np.max(abs(G.sum(axis=(1,2))-fw))),'max_pressure_rows_err':float(np.max(abs(M.sum(axis=2)-P))),'max_pressure_total_err':float(np.max(abs(M.sum(axis=(1,2))-Pfull))),'max_zone_Rsum':float(max(abs(sum(r['zone_R'])-r['R']) for r in rows))}
 return out
if __name__=='__main__':print(json.dumps(audit(sys.argv[1]),indent=2))
