"""Preserve local traces and minimal matched upstream records used in the report."""
import argparse
import csv
import io
import json
from pathlib import Path
import zipfile


def table(rows):
    out=io.StringIO()
    writer=csv.DictWriter(out,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    return out.getvalue()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives',type=Path);parser.add_argument('results',type=Path)
    p=parser.parse_args()
    with zipfile.ZipFile(p.results/'putanje.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as out:
        for path in sorted(p.results.glob('*.csv')):out.write(path,'simulations/'+path.name)
        for path in sorted(p.archives.glob('record-*.zip')):
            panel=path.stem.removeprefix('record-')
            with zipfile.ZipFile(path) as r:
                out.writestr('archives/'+panel+'/energy_trace.csv',r.read('result/energy_trace.csv'))
                record=json.loads(r.read('result/packets.json'))
                out.writestr('archives/'+panel+'/record.json',json.dumps([{'t':x['t'],'Z':x['Z'],'Q':x['Q'],'W':x['W']} for x in record],separators=(',',':')))
            with zipfile.ZipFile(p.archives/f'breathing-{panel}.zip') as b:
                breath=json.loads(b.read('result/packets.json'))
                out.writestr('archives/'+panel+'/bands.csv',table([dict(t=x['t'],**{f'band{i}':v for i,v in enumerate(x['band_means'])}) for x in breath]))
            spatial=p.archives/f'spatial-{panel}.zip'
            if spatial.exists():
                with zipfile.ZipFile(spatial) as s:
                    rows=json.loads(s.read('result/packets.json'))
                    out.writestr('archives/'+panel+'/regions.json',json.dumps([{'t':x['t'],'Z':x['Z'],'E':x['E'],'regions':x['regions']} for x in rows],separators=(',',':')))
    with zipfile.ZipFile(p.results/'putanje.zip') as archive: assert archive.testzip() is None


if __name__=='__main__':
    main()
