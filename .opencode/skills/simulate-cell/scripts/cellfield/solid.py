"""Small-strain bilayer mechanics. Constant-strain triangles + remote crack estimate."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
def mechanics(p):
    # Units µm, MPa. Unit out-of-plane thickness. Normal reaction per width.
    n,m=p['nx'],p['nl'];h=p['h1']+p['h2'];w=p['width']
    xe=np.linspace(0,w,n+1);ye=np.r_[np.linspace(0,p['h1'],m+1),np.linspace(p['h1'],h,m+1)[1:]]
    X,Y=np.meshgrid(xe,ye); ids=np.arange(X.size).reshape(X.shape)
    low=ids[:-1,:-1].ravel()
    tri=np.vstack((np.c_[low,low+1,low+n+2],np.c_[low,low+n+2,low+n+1]))
    a,b=X.ravel()[tri],Y.ravel()[tri]
    dv=(a[:,1]-a[:,0])*(b[:,2]-b[:,0])-(a[:,2]-a[:,0])*(b[:,1]-b[:,0])
    B=np.zeros((len(a),3,6))
    B[:,0,::2]=B[:,2,1::2]=(np.roll(b,-1,1)-np.roll(b,-2,1))/dv[:,None]
    B[:,1,1::2]=B[:,2,::2]=(np.roll(a,-2,1)-np.roll(a,-1,1))/dv[:,None]
    E=np.where(b.mean(1)<p['h1'],p['E1'],p['E2'])
    nu=p['nu']
    D=(E/(1-nu**2))[:,None,None]*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)*.5]])
    ke=(dv/2)[:,None,None]*(B.transpose(0,2,1)@D@B)
    dof=np.stack([2*tri,2*tri+1],axis=2).reshape(len(a),6)
    K=coo_matrix((ke.ravel(),(np.repeat(dof,6,axis=1).ravel(),np.tile(dof,(1,6)).ravel())),shape=(2*X.size,)*2).tocsr()
    # bottom roller, fixed horizontal drift at origin. top tensile (+) or compressive (-) traction.
    free=np.ones(K.shape[0],bool);free[0]=False;free[ids[0]*2+1]=False
    v=np.zeros(len(free));f=np.zeros_like(v)
    tr=p['load']*(1+p['amp']*np.cos(2*np.pi*(xe[:-1]+xe[1:])/(2*w)))
    for i in [ids[-1,1:],ids[-1,:-1]]:f[2*i+1]+=tr*np.diff(xe)/2
    v[free]=spsolve(K[free][:,free],f[free])
    strain=(B@v[dof][...,None])[:,:,0]
    sx,sy,sxy=(D@strain[...,None])[:,:,0].T
    principal=(sx+sy)/2+np.hypot((sx-sy)*.5,sxy)
    mises=np.sqrt(sx*sx-sx*sy+sy*sy+3*sxy*sxy)
    def field(q):return q.reshape(2,2*m,n).mean(0)
    uy=v[1::2].reshape(X.shape)
    resid=K@v-f
    err=abs(resid[~free].sum()+f.sum())/max(abs(f.sum()),1e-8)
    est=max(0,p['load'])*np.sqrt(np.pi*p['flaw']*1e-6)*p['factor']
    return dict(x=(xe[1:]+xe[:-1])/2,y=(ye[1:]+ye[:-1])/2,xedges=xe,yedges=ye,xlabel='横向 (µm)',ylabel='厚度 (µm)',
        fields={'法向应力 (MPa)':field(sy),'面内应力 (MPa)':field(sx),'剪应力 (MPa)':field(sxy),'等效应力 (MPa)':field(mises),'法向应变 (%)':100*field(strain[:,1])},
        series={'横向 (µm)':xe,'顶边位移 (µm)':uy[-1]},metrics={'平均顶边位移 (µm)':np.mean((uy[-1,1:]+uy[-1,:-1])/2),
        '单元最大主应力 (MPa)':principal.max(),'远场 I 型估计 (MPa√m)':est,'远场估计与韧度比':est/p['Kc']},
        checks={'反力平衡':bool(err<1e-7),'自由度残差':bool(np.max(abs(resid[free]))<1e-6*max(1,np.max(abs(f)))),'小应变适用性':bool(np.max(abs(strain))<.03)},
        limits=['二维平面应力、完美粘合、线弹性小变形。拉伸为正。峰值对网格敏感。','断裂指标仅按远场拉应力、给定几何因子和裂纹尺度估算，网格中无裂纹。不能外推压穿、分层或失效时间。'])
MODELS={'solid':dict(title='双层膜应力与变形',scope='三角形有限元 · 底部滚支，顶部周期变化的法向面力，两侧自由。',solve=mechanics,params={
'width':['横向宽度','µm',60.,1,1e4],'h1':['下层厚度','µm',8.,.1,1000],'h2':['上层厚度','µm',10.,.1,1000],
'E1':['下层弹性模量','MPa',150.,.1,1e6],'E2':['上层弹性模量','MPa',240.,.1,1e6],'nu':['泊松比','1',.3,0,.49],
'load':['平均法向应力','MPa',-.6,-1000,1000],'amp':['载荷调制深度','1',.45,0,1.],
'flaw':['名义裂纹半长','µm',.8,.001,100],'factor':['I 型几何因子','1',1.12,.01,20],
'Kc':['断裂韧度','MPa√m',.2,.001,200.],'nx':['横向网格','格',48,6,160],'nl':['每层纵向网格','格',8,2,40]})}

