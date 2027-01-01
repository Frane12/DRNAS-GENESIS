"""Reproduce the targeted extraction from a public, pinned raw tar by HTTP Range.
Does not read the 1.36 TB archive wholesale or execute the authors' programs.
Checks the manifest hash first and independently checks EACH selected payload.
Approximately 1.83 GB downloaded. No user or private data used."""
import os,pathlib,subprocess,hashlib,tarfile,concurrent.futures,sys,json
PIN='83451ddb400ab4fa43494dfa4ab9b722d8b0a8d6'
BASE=f'https://huggingface.co/datasets/tristanbuckmaster/navier-stokes-certificate/resolve/{PIN}/alpha1.tar.part'
PART=195000000000; TOTAL=1362896250880; MANIFEST_HASH='3f7a335b84b6c7631742cacc5343dfcd11cf72f5221ff79b2b9268790b4b22c5'
root=pathlib.Path(os.environ.get('AB_DATA','ab_data'));root.mkdir(exist_ok=True)
URLS={}
def url(part):
 h=subprocess.check_output(['curl','-sS','-I','--connect-timeout','8','--max-time','20',BASE+f'{part:02d}?download=true']).decode()
 return [x.split(':',1)[1].strip() for x in h.splitlines() if x.lower().startswith('location:')][-1]
def read(off,n):
 part=off//PART
 if part not in URLS:URLS[part]=url(part)
 a=off-part*PART;b=a+n-1
 assert b<min(PART,TOTAL-part*PART)
 raw=subprocess.check_output(['curl','-sS','-f','--range',f'{a}-{b}','--max-filesize',str(n),'--max-time','90','-w','%{http_code}',URLS[part]])
 assert raw[-3:]==b'206' and len(raw)==n+3,(raw[-3:],len(raw),n)
 return raw[:-3]
def header(off):
 t=tarfile.TarInfo.frombuf(read(off,512),'utf8','strict')
 return t.name,t.size
name,size=header(0);assert name=='alpha1/SHA256SUMS' and size==7595850
b=read(512,size);assert hashlib.sha256(b).hexdigest()==MANIFEST_HASH;(root/'SHA256SUMS').write_bytes(b)
manifest={x.split('  ',1)[1]:x.split('  ',1)[0] for x in b.decode().splitlines()}
# Offsets in the entire concatenated uncompressed tar; obtained from validated
# headers by bounded ranged probes. Recheck headers rather than trusting offsets.
targets=[
 (7596544,'count/block_options.json',887),
 (7598080,'count/booking_rectangles.json',315946),
 (7915008,'count/cells.json',1253858),
 (9169408,'count/elimination_order.json',66879),
 (30896128,'count/final_parameters.json',8279),
 (1362896064000,'orbit/parameters.json',178914),
 (1344918520320,'orbit/fields/state/cols.npy',182397992),
 (1345100919296,'orbit/fields/state/index.json',176420),
 (1345101096448,'orbit/fields/state/rows.npy',182397992),
 (1345283495424,'orbit/fields/state/values.npy',1459183040)]
results=[]
for off,rel,size in targets:
 assert header(off)==('alpha1/'+rel,size)
 p=root/rel;p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists() and p.stat().st_size==size:
  with open(p,'rb') as f:actual=hashlib.file_digest(f,'sha256').hexdigest()
  if actual==manifest[rel]:print('VERIFIED existing',rel,actual,flush=True);results.append(dict(path=rel,size=size,offset=off,hash=actual));continue
 fd=os.open(str(p),os.O_CREAT|os.O_TRUNC|os.O_RDWR,0o600);os.ftruncate(fd,size);chunk=32*1024*1024
 def piece(i):
  n=min(chunk,size-i);b=read(off+512+i,n);assert os.pwrite(fd,b,i)==n
 with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:list(ex.map(piece,range(0,size,chunk)))
 os.close(fd)
 with open(p,'rb') as f:actual=hashlib.file_digest(f,'sha256').hexdigest()
 assert actual==manifest[rel];print('VERIFIED',rel,actual,flush=True)
 results.append(dict(path=rel,size=size,offset=off,hash=actual))
json.dump(results,open('ab_extracted_hashes.json','w'),indent=2)
