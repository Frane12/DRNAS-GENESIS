"""Persistent append-only evidence library. Re-running import is idempotent."""
import sqlite3, json, csv, io, zipfile, hashlib, pathlib, math, argparse, re
P=pathlib.Path(__file__).resolve().parent

def connect():
 db=sqlite3.connect(P/'memory.sqlite');db.executescript('''CREATE TABLE IF NOT EXISTS relations(key TEXT PRIMARY KEY, factors INTEGER NOT NULL, versions INTEGER NOT NULL, status TEXT NOT NULL DEFAULT 'dimensionally_admissible');
 CREATE TABLE IF NOT EXISTS documents(source TEXT, path TEXT, sha256 TEXT, content BLOB, PRIMARY KEY(source,path));
 CREATE TABLE IF NOT EXISTS archives(name TEXT PRIMARY KEY,sha256 TEXT,size INTEGER, members INTEGER);
 CREATE TABLE IF NOT EXISTS experiments(id TEXT PRIMARY KEY,status TEXT,record TEXT);
 CREATE TABLE IF NOT EXISTS references_(id TEXT PRIMARY KEY,url TEXT,note TEXT);''');return db

def key(exps):
 q=sorted((k,int(v)) for k,v in exps.items() if v); g=math.gcd(*(v for k,v in q)); sign=1 if q[0][1]>0 else -1
 return json.dumps({k:sign*v//g for k,v in q},separators=(',',':'))
def add_rel(db, rows, version):
 bit=1<<(version-50)
 db.executemany('INSERT INTO relations(key,factors,versions) VALUES (?,?,?) ON CONFLICT(key) DO UPDATE SET versions=relations.versions | excluded.versions', ((k,len(q),bit) for q in rows if (k:=key(q))))
def digest(data):return hashlib.sha256(data).hexdigest()
def ingest(db,folder):
 sources=sorted(folder.glob('DRNAS_YM*.zip'))
 sources=[p for p in sources if (m:=re.match(r'DRNAS_YM(\d+)',p.name)) and int(m[1])<=52]
 for p in sources:
  v=int(re.match(r'DRNAS_YM(\d+)',p.name)[1]); data=p.read_bytes()
  with zipfile.ZipFile(io.BytesIO(data)) as z:
   db.execute('INSERT OR IGNORE INTO archives VALUES(?,?,?,?)',(p.name,digest(data),len(data),len(z.infolist())))
   for f in z.infolist():
    if f.is_dir():continue
    name=pathlib.PurePosixPath(f.filename).name
    if name.lower().startswith('readme') or name.endswith('.json') and ('result' in name or 'summary' in name or 'frozen' in name or 'operator' in name or 'vacuum' in name):
     d=z.read(f);db.execute('INSERT OR IGNORE INTO documents VALUES(?,?,?,?)',(p.name,f.filename,digest(d),d))
    if v==50 and name=='results.json' and '/' not in f.filename:
     j=json.loads(z.read(f));add_rel(db,j['candidates'],v)
    if v in (51,52) and name=='relations.csv':
     with z.open(f) as raw:
      add_rel(db,(json.loads(r['exponents_json']) for r in csv.DictReader(io.TextIOWrapper(raw,encoding='utf-8'))),v)
   db.commit()
 # Prior phases stored as historical records, not promoted to laws.
 for id,url in [('YM35','https://github.com/Frane12/DRNAS-SAT/tree/experiment/ym35-volume-limit'),('YM36','https://github.com/Frane12/DRNAS-SAT/tree/experiment/ym36-signed-pairs'),('YM37','https://github.com/Frane12/DRNAS-SAT/tree/experiment/ym37-collective-loops'),('YM38','https://github.com/Frane12/DRNAS-SAT/tree/experiment/ym38-wave'),('YM39','https://github.com/Frane12/DRNAS-SAT/tree/experiment/ym39-soft-mode-audit'),('YM40','https://github.com/Frane12/DRNAS-SAT/tree/experiment/ym40-variational-soft-search')]:db.execute('INSERT OR IGNORE INTO references_ VALUES(?,?,?)',(id,url,'Prior repository reference; remote archive not embedded'))
 for id,status,name in [('YM52-Schrodinger','conditional_reconstruction','wave_summary.json'),('YM53-Maxwell','conditional_reconstruction','maxwell_summary.json')]:
  if id.startswith('YM52'):
   with zipfile.ZipFile(folder/'DRNAS_YM52_discovery.zip') as z:record=z.read(name).decode()
  else:record=(P/name).read_text()
  db.execute('INSERT OR IGNORE INTO experiments VALUES(?,?,?)',(id,status,record))
 db.commit()
def stats(db):
 return {'unique_relations':db.execute('SELECT count(*) FROM relations').fetchone()[0], 'by_version':{f'YM{v}':db.execute('SELECT count(*) FROM relations WHERE versions & ? !=0',(1<<(v-50),)).fetchone()[0] for v in (50,51,52)},'archives':db.execute('SELECT count(*) FROM archives').fetchone()[0],'documents':db.execute('SELECT count(*) FROM documents').fetchone()[0],'experiments':db.execute('SELECT count(*) FROM experiments').fetchone()[0],'remote_references':db.execute('SELECT count(*) FROM references_').fetchone()[0],'integrity':db.execute('PRAGMA integrity_check').fetchone()[0]}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--import-dir',type=pathlib.Path);a.add_argument('--find');a.add_argument('--experiment');a.add_argument('--stats',action='store_true');args=a.parse_args();db=connect()
 if args.import_dir:ingest(db,args.import_dir)
 if args.find:
  for row in db.execute('SELECT key,status,versions FROM relations WHERE key LIKE ? LIMIT 20',('%"'+args.find+'"%',)):print(row)
 if args.experiment:
  row=db.execute('SELECT record FROM experiments WHERE id=?',(args.experiment,)).fetchone();print(row[0] if row else 'UNKNOWN')
 if args.stats or args.import_dir:print(json.dumps(stats(db),indent=2))
 db.close()
