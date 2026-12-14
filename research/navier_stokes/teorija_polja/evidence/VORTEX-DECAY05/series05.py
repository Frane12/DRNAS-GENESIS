"""Compact time-series used for the figure and the moving-threshold table."""
from audit05 import get
import csv
f=get('signed',256,1);m=get('moving',256,2);a=get('align',256,4)
fkeys=['F','h','f','P','Pminus','Ldir','Ledge','signed','actual']
mkeys=['k','h','F','signed','shift','full','actual_full']
with open('series05.csv','w',newline='') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(['t','peak','F0']+['k20_'+k for k in fkeys]+['moving16_'+k for k in mkeys]+['eta20'])
    for i,r in enumerate(f):
        v=r['k']['20'];row=[r['t'],r['peak'],r['k']['0']['F']]+[v[k] for k in fkeys]
        row+=([m[i//2]['k']['16'][k] for k in mkeys] if i%2==0 else [None]*len(mkeys))
        row+=[a[i//4]['k']['s20']['eta'] if i%4==0 else None]
        writer.writerow(['' if z is None else format(z,'.11g') for z in row])
