"""Instrument the committed MAC kernel without changing its initial field or RHS."""
from pathlib import Path
import sys
import subprocess
import zipfile

src=Path('../spatial_zone_replay/tg_stages.cpp').read_text()
assert src.count('if(k<0)return;')==1
src=src.split('  if(k<0)return;')[0]
src=src.replace(' if(argc<4) return 1;', ' if(argc!=4) return 1;')
src=src.replace('nu=0.002, T=atof(argv[3]);','nu=0.002;')
src=src[:src.index(' puts("k,t')]+Path('measure.inc').read_text()+'\n'+src[src.index(' auto rhs='):]
end=Path('advance.inc').read_text()
root=Path(sys.argv[1]).resolve()
root.mkdir(parents=True,exist_ok=True)
with zipfile.ZipFile('../../zajednicka_ograda/inputs/late_seed.zip') as archive:
    (root/'seed.bin').write_bytes(archive.read('snap/u_96_2_1024.f64'))
(root/'audit.cpp').write_text(src+end)
subprocess.run(['g++','-std=c++17','-O3','-march=native',str(root/'audit.cpp'),
                '-l:libfftw3.so.3','-o',str(root/'audit')],check=True)
