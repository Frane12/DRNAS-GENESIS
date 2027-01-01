import json,sys,numpy as np
for path in sys.argv[1:]:
 d=json.load(open(path));r=d['rows'][-1];n=np.array(r['direction']);a=np.array(r['actual_vector']);b=np.array(r['response_vectors'][0]);M=r.get('physical_absolute_receiver');print(f'| {path} | {d["N"]} | {d["Q"]} | {d["Kp"]} | {d["dt"]:.4g} | {r["actual"]:.10g} | {r["physical"]:+.10g} | {r["e"]:+.10g} | {r["observation"]:+.10g} | {max(x["closure_sup"] for x in d["rows"]):.4g} |')
 if M is not None:print('coherence M',M,'norm',np.linalg.norm(b),'q',np.linalg.norm(b)/M,'D',1-(np.linalg.norm(b)/M)**2,'receiver',r['receiver'],'dir',n)
