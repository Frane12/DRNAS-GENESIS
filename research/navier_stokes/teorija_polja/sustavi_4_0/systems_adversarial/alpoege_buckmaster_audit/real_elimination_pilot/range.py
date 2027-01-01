import subprocess,sys,tarfile,hashlib,os,math,re,time
from pathlib import Path
PIN='83451ddb400ab4fa43494dfa4ab9b722d8b0a8d6';PART=195000000000;TOTAL=1362896250880
BASE=f'https://huggingface.co/datasets/tristanbuckmaster/navier-stokes-certificate/resolve/{PIN}/alpha1.tar.part';URL={}
def url(i):
 h=subprocess.check_output(['curl','-sS','-I','--connect-timeout','10','--max-time','35',BASE+f'{i:02d}?download=true']).decode();return [x.split(':',1)[1].strip() for x in h.splitlines() if x.lower().startswith('location:')][-1]
def read(off,n):
 i=off//PART;a=off%PART;b=a+n-1;assert b<min(PART,TOTAL-i*PART)
 if i not in URL:URL[i]=url(i)
 for attempt in range(2):
  p=subprocess.run(['curl','-sS','-f','--range',f'{a}-{b}','--max-filesize',str(n),'--max-time','60','-w','%{http_code}',URL[i]],stdout=subprocess.PIPE)
  if p.returncode==0 and p.stdout[-3:]==b'206' and len(p.stdout)==n+3:return p.stdout[:-3]
  URL[i]=url(i)
 raise RuntimeError((off,n,len(p.stdout),p.stdout[-3:]))
def header(off):
 t=tarfile.TarInfo.frombuf(read(off,512),'utf8','strict');return off,t.name,t.size
def span(n):return 512+((n+511)//512)*512
if __name__=='__main__':
 b=read(0,8<<20)
 for i in range(0,len(b)-511,512):
  if b[i+257:i+262]!=b'ustar':continue
  try:
   t=tarfile.TarInfo.frombuf(b[i:i+512],'utf8','strict');print(i,t.name,t.size,flush=True)
   if 'SHA256SUMS' in t.name:
    data=b[i+512:i+512+t.size] if i+512+t.size<=len(b) else read(i+512,t.size);Path('/tmp/ab2/manifest').write_bytes(data);assert hashlib.sha256(data).hexdigest()=='3f7a335b84b6c7631742cacc5343dfcd11cf72f5221ff79b2b9268790b4b22c5';print('MANIFEST',hashlib.sha256(data).hexdigest(),flush=True)
  except Exception as e: print(e)
