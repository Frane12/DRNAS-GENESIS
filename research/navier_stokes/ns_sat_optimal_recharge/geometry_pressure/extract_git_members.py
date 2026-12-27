import json,zipfile,subprocess,re,os,struct,zlib,hashlib,concurrent.futures
from pathlib import Path
assets=json.load(open('asset_metadata.json'));out=Path('git_fields');out.mkdir(exist_ok=True)
select={'1798009467946':['lab/field_6.f32','lab/field_137.f32','lab/field_180.f32'],'1798010177689':['lab/field_412.f32','lab/field_542.f32'],'1798010715193':['lab/field_574.f32','state.f32'],'1797926289648':['lab/field_1114.f32','lab/field_1405.f32']}
jobs=[]
for a in assets:
 key=next(x for x in select if x in a['name']);p=Path('git_zip_tails')/(a['name']+'.tail');hd=p.with_suffix('.headers').read_text();start,end,total=map(int,re.findall(r'content-range: bytes (\d+)-(\d+)/(\d+)',hd,re.I)[-1]);idx=p.with_suffix('.index');f=open(idx,'wb');f.seek(start);f.write(p.read_bytes());f.close()
 with zipfile.ZipFile(idx) as z:
  for name in select[key]+['state.json','parameters.txt','README.md','lab/yoyo.csv','lab/transitions.csv']:
   i=z.getinfo(name);jobs.append((a,key,i,total))
 idx.unlink()
def get(job):
 a,key,i,total=job;dst=out/key/i.filename;dst.parent.mkdir(parents=True,exist_ok=True);start=i.header_offset;end=min(total-1,start+30+len(i.filename.encode())+65535+i.compress_size-1);tmp=dst.with_suffix(dst.suffix+'.range');subprocess.run(['curl','-fLsS','--max-time','120','-r',f'{start}-{end}',a['url'],'-o',str(tmp)],check=True);dat=tmp.read_bytes();assert dat[:4]==b'PK\x03\x04',(key,i.filename,dat[:30]);nl,xl=struct.unpack_from('<HH',dat,26);b=dat[30+nl+xl:30+nl+xl+i.compress_size];assert len(b)==i.compress_size;raw=zlib.decompress(b,-15) if i.compress_type==8 else b;assert len(raw)==i.file_size and (zlib.crc32(raw)&0xffffffff)==i.CRC;dst.write_bytes(raw);tmp.unlink();return dict(source=a['url'],member=i.filename,path=str(dst),size=i.file_size,CRC=i.CRC,sha256=hashlib.sha256(raw).hexdigest())
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 results=[]
 for x in ex.map(get,jobs):results.append(x);print(x['path'],x['size'],flush=True)
Path('git_fields_manifest.json').write_text(json.dumps(results,indent=2))
