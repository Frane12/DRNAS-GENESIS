import json,pathlib,subprocess,hashlib,concurrent.futures,os
root=pathlib.Path(os.environ.get('AB_SOURCE','ab_source'))
if not pathlib.Path('ab_tree.json').exists():
 subprocess.run(['curl','-sS','-f','--max-filesize','12000000','https://api.github.com/repos/tristanbuckmaster/navier-stokes/git/trees/04d6f97e4a3092e2ab0f210a319eb97b551068ee?recursive=1','-o','ab_tree.json'],check=True)
paths=[x['path'] for x in json.load(open('ab_tree.json'))['tree'] if x['type']=='blob' and x['path'].startswith('certificate/nsorbit/') and x['path'].endswith(('.py','.cu','.cuh'))]
print('source files',len(paths),flush=True)
base='https://raw.githubusercontent.com/tristanbuckmaster/navier-stokes/04d6f97e4a3092e2ab0f210a319eb97b551068ee/'
def get(p):
 q=root/p;q.parent.mkdir(parents=True,exist_ok=True)
 subprocess.run(['curl','-sS','-f','--max-filesize','3000000','--connect-timeout','10','--max-time','60',base+p,'-o',str(q)],check=True)
 return (p,hashlib.sha256(q.read_bytes()).hexdigest())
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex: results=list(ex.map(get,paths))
h=hashlib.sha256(('\n'.join(sorted(x[1] for x in results))+'\n').encode()).hexdigest()
print('source hash',h,flush=True)
json.dump(dict(count=len(paths),hash=h,files=results),open('ab_codehash.json','w'),indent=2)
