"""Lossless compact K5 controls. Restore all native zeros and verify original hashes."""
from pathlib import Path
import numpy as np
import sys,zipfile,hashlib,struct,json

def digest(data):
    return hashlib.sha256(data).hexdigest()

def compact(raw):
    n,m,t=struct.unpack_from('=iid',raw)
    k=(n-1)//3
    ix=np.arange(-k,k+1)%n
    a=np.frombuffer(raw,complex,3*n*n*(n//2+1),16).reshape(3,n,n,-1)
    return raw[:16]+a[:,ix[:,None],ix[None,:],:k+1].tobytes()+raw[-24*m:]

def original(data):
    n,m,t=struct.unpack_from('=iid',data)
    if n not in (64,96,128,144,160) or m!=7168:raise ValueError('frame')
    k=(n-1)//3
    ix=np.arange(-k,k+1)%n
    a=np.zeros((3,n,n,n//2+1),complex)
    a[:,ix[:,None],ix[None,:],:k+1]=np.frombuffer(data[16:-24*m],complex).reshape(3,len(ix),len(ix),k+1)
    return data[:16]+a.tobytes()+data[-24*m:]

def pack(root,lane,output):
    output.mkdir(exist_ok=True,parents=True)
    path=root/'flow'/lane
    book={}
    if 'COMPLETE' not in (path/'trace').read_text():raise ValueError(lane)
    with zipfile.ZipFile(output/(lane+'.zip'),'w',zipfile.ZIP_STORED) as z:
        z.write(path/'trace','trace')
        for f in sorted(path.glob('state*.bin')):
            raw=f.read_bytes()
            data=compact(raw)
            if raw!=original(data):raise ValueError('nonzero tail')
            book[f.name]=digest(raw)
            if book[f.name]!=json.loads((root/'clock'/lane/(f.stem+'.json')).read_bytes())['field_sha']:
                raise ValueError('detached snapshot')
            z.writestr(f.name,data)
        z.writestr('sha256.json',json.dumps(book,indent=2))
    print(lane,len(book),flush=True)

def unpack(path,folder):
    lane=folder/'flow'/path.stem
    lane.mkdir(exist_ok=True,parents=True)
    with zipfile.ZipFile(path) as z:
        book=json.loads(z.read('sha256.json'))
        for name,h in book.items():
            if Path(name).name!=name or not name.startswith('state_t') or not name.endswith('.bin'):
                raise ValueError('bad frame name')
            raw=original(z.read(name))
            out=lane/name
            if digest(raw)!=h or (out.exists() and digest(out.read_bytes())!=h):
                raise ValueError('wrong state')
            out.write_bytes(raw)
        (lane/'trace').write_bytes(z.read('trace'))

if __name__=='__main__':
    if sys.argv[1]=='pack':
        for name in sys.argv[3:]:
            pack(Path(sys.argv[2]),name,Path(sys.argv[2])/'controls')
    elif sys.argv[1]=='unpack':
        for path in sys.argv[3:]:unpack(Path(path),Path(sys.argv[2]))
    else:raise ValueError('pack or unpack')
