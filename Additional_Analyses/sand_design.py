import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import csv,itertools,sys
import numpy as np
def law(x,xu,k,n,yu):
    u=np.where(abs(x)>=xu,0.5*xu,abs(x))
    A=1-2*n
    B=2*n*u/xu-(1-n)*(1+u*k/yu)
    C=(1-n)*u*k/yu-n*(u/xu)**2
    Y=2*C/(np.sqrt(np.maximum(0,B*B-4*A*C))-B)
    D=-((2*n/xu-(1-n)*k/yu)*Y+(1-n)*k/yu-2*n*u/xu**2)/(2*A*Y+B)
    return np.sign(x)*yu*np.where(abs(x)>=xu,1,Y),yu*np.where(abs(x)>=xu,0,D)
def solve(row,ne=40,levels=39,tol=1e-8,control=False):
    D0,D,L,h,H=map(float,[row[x] for x in ('D0_m','D_actual_m','L_m','h_m','H_N')])
    dr=float(row['Dr'])
    t=float(row['wall'])
    E=200e9
    EI=E*np.pi*D**3*t/8
    GA=.5*E/2.6*np.pi*D*t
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
    horizontal=np.zeros(32)
    if control:
        F[0],F[1]=1,-h
    for frac in np.linspace(0,1,levels+1)[1:]:
        if control:state[:,0]=frac*.08*D
        for it in range(60):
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
            R=(mom*W)@B+(p*W)@N+(m*W)@T-(horizontal[:,None]*F if control else frac*F)
            R[:,I]+=state[:,I]*(le*GA)
            R[:,[-2]]+=base*sb*bD**2
            R[:,[-1]]+=tor*sb*rD**3
            den=np.maximum(1,np.abs(horizontal)*np.linalg.norm(F*scale)) if control else np.linalg.norm(F*scale*frac)
            residuals=np.linalg.norm(R*scale,axis=1)/den
            res=residuals.max()
            if res<tol:break
            J=K+N.T@((dp*W)[:,:,None]*N)+T.T@((dmv*W)[:,:,None]*N+(dmt*W)[:,:,None]*T)
            J[:,[-2],[-2]]+=dbase*sb*bD/ub
            J[:,[-1],[-1]]+=dtor*sb*rD**3/ub
            active=residuals>=tol
            if control:J[:,:,0]=-F
            correction=np.linalg.solve(J[active],R[active,:,None])[:,:,0]
            if control:
                horizontal[active]-=correction[:,0]
                correction[:,0]=0
            state[active]-=correction
        else:raise RuntimeError((row['path_id'],res,frac))
    if control:return horizontal[0]
    tip=(abs(np.diff(t1,axis=1))+6*abs(eta))*EI/le
    return state[:,0],np.max(abs(mom),axis=1),np.max(tip,axis=1),res

def shares(x,bits):
    series=[]
    for perm in itertools.permutations(range(len(bits))):
        u=0
        row=np.zeros(len(bits))
        for i in perm:
            row[i]=x[u+bits[i]]-x[u]
            u+=bits[i]
        series.append(row)
    phi=np.mean(series,axis=0)
    assert abs(phi.sum()-x[-1]+x[0])<1e-9*max(abs(x))
    return abs(phi)/sum(abs(phi))
def calculate(row,n,levels,tol):
    y,p,e,res=solve(row,n,levels,tol)
    info=dict(row,elements=n,levels=levels+1,tolerance=tol,largest_displacement_ratio=max(abs(y))/float(row['D_actual_m']))
    a=np.arange(16)
    for q,x in [('head',y),('gauss',p),('element',e)]:
        info[q+'_gap_pct']=100*abs(x[0]/x[-1]-1)
        for name,indices in [('A',a+16*((a>>1)&1)),('B',a+16*(a&1))]:
            score=shares(x[indices],[1,2,4,8])
            info[q+'_'+name]=['p','m','Hb','Mb'][score.argmax()]
            info[q+'_'+name+'_p_pct']=100*score[0]
            info[q+'_'+name+'_m_pct']=100*score[1]
        info[q+'_group_pct']=100*shares(x,[19,4,8])[0]
        for i,v in enumerate(x):
            info[q+'_%02d'%i]=v
    return info
def inputs():
    for j,(ld,hd,wt) in enumerate(itertools.product([3.4,4.8],[7,11],[.013,.020])):
        row=dict(D0_m=7.5,D_actual_m=7.5,L_m=7.5*ld,h_m=7.5*hd,H_N=0,Dr=.7,wall=7.5*wt)
        href=solve(row,control=True)
        for k,(frac,step) in enumerate(itertools.product([.25,.85],[-.075,.075])):
            yield dict(row,path_id='E%02d'%(j*4+k+1),H_N=frac*href,D_actual_m=7.5*(1+step),load_fraction=frac)
def mesh_cases(base):
    seen=set()
    with open(base/'results/mechanism/formal/vertex_responses.csv',encoding='utf-8-sig') as f:
        for t in csv.DictReader(f):
            if t['soil_id']=='1' or t['path_id'] in seen: continue
            seen.add(t['path_id'])
            row={k:t[k] for k in ('D0_m','D_actual_m','L_m','h_m','H_N','load_fraction','path_id')}
            yield dict(row,Dr=.55 if t['soil_id']=='2' else .85,wall=float(t['D0_m'])*.15/8.75)
def tabulate(rows,dest,n,levels,tol):
    with dest.open('w',encoding='utf8',newline='') as f:
        for j,inp in enumerate(rows):
            data=calculate(inp,n,levels,tol)
            if j==0:
                w=csv.DictWriter(f,fieldnames=list(data))
                w.writeheader()
            w.writerow(data)
            f.flush()
if __name__=='__main__':
    folder=Path(__file__).resolve().parent
    base=Path(sys.argv[1]) if len(sys.argv)>1 else folder.parent/'Computation'
    tabulate(inputs(),folder/'factorial.csv',40,39,1e-8)
    tabulate(mesh_cases(base),folder/'mesh.csv',80,9,1e-7)
