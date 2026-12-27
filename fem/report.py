import pickle,sys,json,numpy as np
from fem.post import *
OUT={}; SUM=[]
for n in ('KR-001','KR-101','KR-201','KR-301','KR-401','KR-501','KR-601'):
    for sfx in ('_c',''):
        try: r=pickle.load(open(ROOT/f'out/fem_{n}{sfx}.pkl','rb'))
        except FileNotFoundError: continue
        j=r['joint']; w=np.vstack([at(x,j,r['ref']) for x in wrenches(j)]); mx,am,idx=envelope(r,w); C=r['C']; k=np.argmax(mx)
        print(n+sfx,r['mat'],'dof',r['dof'],'max %.0f p99.9 %.0f p99 %.0f p90 %.0f'%(mx.max(),*np.percentile(mx,[99.9,99,90])),'at',r['p'][:,k].round(0),'rot MNm/rad',(1/np.diag(C)[3:]/1e9).round(2),'lin N/um',(1/np.diag(C)[:3]/1e3).round(0))
        SUM.append(dict(part=n,coarse=bool(sfx),mat=r['mat'],dof=int(r['dof']),max=float(mx.max()),p999=float(np.percentile(mx,99.9)),p99=float(np.percentile(mx,99)),at=r['p'][:,k].round(0).tolist(),kr=(1/np.diag(C)[3:]/1e9).tolist(),kt=(1/np.diag(C)[:3]/1e3).tolist()))
        X=np.ones((6,6)); X[:3,:3]=1e-3; X[3:,3:]=1e3; C=(C+C.T)/2; OUT[n]=dict(C=(C*X).tolist(),ref=(np.array(r['ref'],float)*1e-3).tolist())
json.dump(OUT,open(ROOT/'out/fem_compliance.json','w')); json.dump(SUM,open(ROOT/'out/fem_summary.json','w'),indent=1)
