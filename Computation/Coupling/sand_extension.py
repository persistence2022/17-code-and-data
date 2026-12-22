import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import csv,itertools
import numpy as np
def law(x,xu,k,n,yu):
    u=np.where(abs(x)>=xu,0.5*xu,abs(x))
    A=1-2*n
    B=2*n*u/xu-(1-n)*(1+u*k/yu)
    C=(1-n)*u*k/yu-n*(u/xu)**2
    Y=2*C/(np.sqrt(np.maximum(0,B*B-4*A*C))-B)
    D=-((2*n/xu-(1-n)*k/yu)*Y+(1-n)*k/yu-2*n*u/xu**2)/(2*A*Y+B)
    return np.sign(x)*yu*np.where(abs(x)>=xu,1,Y),yu*np.where(abs(x)>=xu,0,D)
def solve(row,levels=39):
    D0,D,L,h,H=map(float,[row[x] for x in ('D0_m','D_actual_m','L_m','h_m','H_N')])
    dr=.55 if row['soil_id']=='2' else .85
    t=D0*.15/8.75
    E=200e9
    EI=E*np.pi*D**3*t/8
    GA=.5*E/2.6*np.pi*D*t
    ne=40
    le=L/ne
    nq,nd=ne*4,ne*3+2
    N,T,B=np.zeros((3,nq,nd))
    gp,gw=np.polynomial.legendre.leggauss(4)
    z=(np.repeat(np.arange(ne),4)+np.tile((gp+1)*.5,ne))*le
    W=np.tile(gw,ne)*le/2
    for i in range(ne):
        for j,s in enumerate((gp+1)/2):
            k=4*i+j
            r=s*(1-s)
            N[k,3*i:3*i+5]=[1-3*s**2+2*s**3,le*(1-s)*r,le*(1-2*s)*r,3*s**2-2*s**3,-le*s*r]
            T[k,3*i:3*i+5]=[-6*r/le,1-4*s+3*s**2,-6*r,6*r/le,3*s**2-2*s]
            B[k,3*i:3*i+5]=np.array([6*(2*s-1)/le,6*s-4,6*(2*s-1),6*(1-2*s)/le,6*s-2])/le
    K=EI*(B.T*W)@B
    I=np.arange(2,nd,3)
    K[I,I]+=le*GA
    F=np.zeros(nd)
    F[:2]=H,-h*H
    sig=10090*z
    e=.741-.056/.15*(dr-.45)
    u=np.sqrt(sig*101300/.6)*(.3+.7*e**2)/(875*101300)
    ub=u[0]*np.sqrt(L/z[0])
    sb=10090*L
    pD,mD,bD,rD,cD=[D0+(D-D0)*((np.arange(32)[:,None]>>k)&1) for k in range(5)]
    def p_law(v,dx):
        y,dy=law(v/(dx*u),146.1-92.11*dr,8.731-.6982*dr-.9178*z/dx,.917+.06193*dr,.3667+25.89*dr+(.3375-8.9*dr)*z/L)
        return y*sig*dx,dy*sig/u
    state=np.zeros((32,nd))
    scale=np.ones(nd)
    scale[::3]=D
    for frac in np.linspace(0,1,levels+1)[1:]:
        for it in range(40):
            v=state@N.T
            theta=state@T.T
            p,dp=p_law(v,pD)
            pi,dpi=p_law(v,cD)
            mu=.2605+(-.1989+.2019*dr)*z/L
            mn=np.clip(17*theta/u,-mu,mu)
            m=mn*abs(pi)*mD
            dmv=mn*np.sign(pi)*dpi*mD
            dmt=(abs(mn)<mu)*17/u*abs(pi)*mD
            a=L/bD
            base,dbase=law(state[:,[-2]]/(ub*bD),.515+2.883*dr+(.1695-.7018*dr)*a,6.505-2.985*dr+(-.007969-.4299*dr)*a,.09978+.7974*dr+(.004994-.07005*dr)*a,.09952+.7996*dr+(.03988-.1606*dr)*a)
            tor,dtor=law(state[:,[-1]]/ub,44.89,.3515,.300+.4986*dr,.09981+.371*dr+(.01998-.09041*dr)*L/rD)
            v1=state[:,::3]
            t1=state[:,1::3]
            shear=state[:,2::3]
            eta=(v1[:,:-1]-v1[:,1:])/le+(t1[:,:-1]+t1[:,1:])/2+shear
            mom=((np.diff(t1,axis=1)[:,:,None]+6*gp*eta[:,:,None])*(EI/le)).reshape(32,-1)
            R=(mom*W)@B+(p*W)@N+(m*W)@T-frac*F
            R[:,I]+=state[:,I]*(le*GA)
            R[:,[-2]]+=base*sb*bD**2
            R[:,[-1]]+=tor*sb*rD**3
            residuals=np.linalg.norm(R*scale,axis=1)/np.linalg.norm(F*scale*frac)
            res=residuals.max()
            if res<1e-9:break
            J=K+N.T@((dp*W)[:,:,None]*N)+T.T@((dmv*W)[:,:,None]*N+(dmt*W)[:,:,None]*T)
            J[:,[-2],[-2]]+=dbase*sb*bD/ub
            J[:,[-1],[-1]]+=dtor*sb*rD**3/ub
            active=residuals>=1e-9
            state[active]-=np.linalg.solve(J[active],R[active,:,None])[:,:,0]
        else:raise RuntimeError((row['path_id'],res,frac))
    return state[:,0],np.max(abs(mom),axis=1),res
def effects(x):
    ans=[]
    for order in itertools.permutations(range(5)):
        a=0
        m=np.zeros(5)
        for j in order:
            b=a|(1<<j)
            m[j]=x[b]-x[a]
            a=b
        ans.append(m)
    avg=np.mean(ans,axis=0)
    y=np.abs(avg)
    return avg,100*y/y.sum()

def main():
    dest=Path(__file__).resolve().parent
    source=dest.parent/'results/mechanism/formal/vertex_responses.csv'
    with source.open(encoding='utf-8-sig') as f:
        paths={r['path_id']:r for r in csv.DictReader(f) if r['soil_id'] in ('2','3')}
    rows=[]
    for k,row in paths.items():
        y,M,res=solve(row)
        out=dict(path_id=k,max_residual=res,in_range=int(max(abs(y))/float(row['D_actual_m'])<=.1))
        for q,x in zip(('u','M'),(y,M)):
            avg,s=effects(x)
            names=('p','m','Hb','Mb','p_in_m')
            for name,pct,value in zip(names,s,avg):
                out[q+'_'+name]=pct
                out[q+'_'+name+'_signed']=value
            out[q+'_top_within_0p001pp']='|'.join(name for name,pct in zip(names,s) if s.max()-pct<=.001)
            for j,obs in enumerate(x):
                out[f'{q}_mask{j:02}']=obs
        rows.append(out)
    with (dest/'sand_extension.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

if __name__=='__main__':
    main()
