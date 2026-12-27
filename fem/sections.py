"""Rigid-body rotation of slices of a part under the unit wrenches: shows where the compliance sits."""
import pickle,sys,numpy as np; from pathlib import Path
R=Path(__file__).resolve().parent.parent
def fit(p,u):
    c=p.mean(1,keepdims=True); d=p-c; A=[]; b=[]
    n=d.shape[1]; A=np.zeros((3*n,6)); A[0::3,0]=A[1::3,1]=A[2::3,2]=1; A[0::3,4]=d[2]; A[0::3,5]=-d[1]; A[1::3,3]=-d[2]; A[1::3,5]=d[0]; A[2::3,3]=d[1]; A[2::3,4]=-d[0]
    return np.linalg.lstsq(A,u.T.ravel(),rcond=None)[0]
r=pickle.load(open(R/f'out/fem_{sys.argv[1]}_c.pkl','rb')); ax=int(sys.argv[2]); p=r['p']
for lo,hi in zip(*[iter(map(float,sys.argv[3:]))]*2):
    k=(p[ax]>lo)&(p[ax]<hi); print(f'{lo:.0f}-{hi:.0f}',k.sum(),'rot (1e-6 rad per Nm) from Mx,My,Mz:',[round(float(fit(p[:,k],r['U'][:,k,3+i])[3+i])*1e9,3) for i in range(3)])
