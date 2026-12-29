from pathlib import Path
import numpy as np,json
base=Path(__file__).parent
out={}
for p in sorted(base.glob('*/turn.csv')):
 a=np.genfromtxt(p,delimiter=',',names=True); rows=[]; pred=[]
 for j in range(17):
  x=a[a['id']==j];t=x['t'];Y=x['Y'];V=x['Yt'];eps=1e-12
  ss=np.where(Y>eps,1,np.where(Y<-eps,-1,0));valid=np.flatnonzero(ss)
  events=[]
  for l,r in zip(valid[:-1],valid[1:]):
   if ss[l]==ss[r]:continue
   tc=t[l]-Y[l]*(t[r]-t[l])/(Y[r]-Y[l])
   v=x[l]
   row={'id':j,'sign':'down' if ss[l]>0 else 'up','left_t':float(t[l]),'right_t':float(t[r]),'linear_crossing':float(tc),'before':{k:float(v[k]) for k in ('Y','F','D','Ft_direct','Ft_feedback','minus_Dt','Yt')}}
   # earliest available forecast 0< lead<=.1 within preceding .2, no future information in forecast expression.
   events.append((l,r,tc))
   rows.append(row)
  # online nonoverlapping fixed horizon alarms; one decision per interval.
  i=0
  while i<len(x):
   if abs(Y[i])<=eps or Y[i]*V[i]>=0 or V[i]==0:
    i+=1;continue
   lead=-Y[i]/V[i]
   if not (0<lead<=.1):
    i+=1;continue
   end=t[i]+.1
   if end>t[-1]:break
   obs=next(((l,r,c) for l,r,c in events if t[l]>=t[i] and t[r]<=end),None)
   pred.append({'id':j,'at':float(t[i]),'guess':float(t[i]+lead),'horizon':.1,'actual':None if obs is None else float(obs[2]),'error':None if obs is None else float(t[i]+lead-obs[2]),'Y':float(Y[i]),'Yt':float(V[i])})
   i=int(np.searchsorted(t,end,side='right'))
 for p0 in pred:
  e=next((x for x in rows if x['id']==p0['id'] and x['left_t']>=p0['at']),None)
  end=p0['at']+.1
  p0['status']='BRACKET_INSIDE' if e and e['right_t']<=end else 'HORIZON_STRADDLE' if e and e['left_t']<end<e['right_t'] else 'NO_CONFIRMED_CROSSING'
  p0['crossing_bracket']=None if not e else [e['left_t'],e['right_t']]
 out[p.parent.name]={'events':rows,'alarms':pred}
 print(p.parent.name,'events',len(rows),'alarms',len(pred),'hit',sum(x['actual'] is not None for x in pred))
 for e in rows:
  if e['id'] in [0,1,2,3,16]: print(e)
 for e in pred:
  if e['id'] in [0,1,2,3,16]:print('PRED',e)
(base/'results.json').write_text(json.dumps(out,indent=2))
