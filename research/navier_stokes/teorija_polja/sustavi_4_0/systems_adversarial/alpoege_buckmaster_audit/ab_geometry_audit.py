import os,json,pathlib,collections
from fractions import Fraction as Q
root=pathlib.Path(os.environ.get('AB_DATA','ab_data'))/'count'; c=json.load(open(root/'cells.json')); H=Q(float.fromhex(c['H0']));ids=[tuple(x['id']) for x in c['cells']];S=set(ids)
correct_boxes=[]
for x in c['cells']:
 l,i,j=x['id'];d=H/2**l;actual=tuple(Q(float.fromhex(y)) for y in x['box']);exp=(i*d,(i+1)*d,j*d,(j+1)*d)
 correct_boxes.append(actual==exp and 0<=i<2**l and 0<=j<2**l)
anc=[]
for l,i,j in ids:
 for t in range(l):
  a=(t,i>>(l-t),j>>(l-t))
  if a in S:anc.append((l,i,j,a))
area=sum(Q(1,4**l) for l,i,j in ids)
def flat(x):
 if isinstance(x,str):return [tuple(map(int,x.split(',')))]
 return [v for a in x for v in flat(a)]
t=json.load(open(root/'elimination_order.json'))['ranges'];o=json.load(open(root/'block_options.json'))['blocks'];f=json.load(open(root/'final_parameters.json'))
blocks=lambda r:[i for x in r for i in range(x['first'],x['last']+1)]
r=dict(cells=len(ids),unique_cells=len(S),every_box_exact_dyadic=all(correct_boxes),ancestor_overlap=len(anc),area_fraction=str(area),full_square_coverage=(len(ids)==len(S) and all(correct_boxes) and not anc and area==1),levels=dict(collections.Counter(l for l,i,j in ids)),tree_ranges=[dict(first=x['first'],last=x['last'],leaves=len(flat(x['tree'])),all_cells_exactly_once=set(flat(x['tree']))==S and len(flat(x['tree']))==len(S)) for x in t],tree_blocks_complete=blocks(t)==list(range(f['par']['ls']+1)),options_blocks_complete=blocks(o)==list(range(f['par']['ls']+1)),port_folder_count=sum(x['port_folders'] for x in o),cell_parameter_m=c['m']==f['par']['m'])
print(json.dumps(r,indent=2));json.dump(r,open('ab_geometry_audit.json','w'),indent=2)
