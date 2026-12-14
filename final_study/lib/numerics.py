import numpy as np
from .foam_fields import read_scalar_field,read_vector_field
from .analytic_reference import stoker,stoker_profile,ritter
def scalar(path,n):
    q=np.asarray(read_scalar_field(path,n))
    assert q.shape==(n,) and np.isfinite(q).all(),str(path)
    return q
def vector(path,n):
    q=np.asarray(read_vector_field(path,n))
    assert q.shape==(n,3) and np.isfinite(q).all(),str(path)
    return q
def exact_average(edges,t,dry=False,hr=.1):
    c=np.sqrt(9.81)
    if dry:pieces=[(-np.inf,-c*t,1.),(-c*t,2*c*t,None),(2*c*t,np.inf,0.)]
    else:
        hp,up,shock=stoker(1.,hr)
        tail=(up-np.sqrt(9.81*hp))*t
        pieces=[(-np.inf,-c*t,1.),(-c*t,tail,None),(tail,shock*t,hp),(shock*t,np.inf,hr)]
    total=np.zeros(len(edges)-1)
    primitive=lambda x:(4*c*c*x-2*c*x*x/t+x*x*x/(3*t*t))/(9*9.81)
    for lo,hi,value in pieces:
        a=np.maximum(edges[:-1],lo);b=np.minimum(edges[1:],hi);m=b>a
        total[m]+=primitive(b[m])-primitive(a[m]) if value is None else value*(b[m]-a[m])
    return total/np.diff(edges)
def radial(x,h,hu,dx):
    X,Y=np.meshgrid(x,x);R=np.hypot(X,Y)
    ur=(hu[:,:,0]*X+hu[:,:,1]*Y)/(R*h)
    ut=(-hu[:,:,0]*Y+hu[:,:,1]*X)/(R*h)
    bins=np.floor(R/dx).astype(int);counts=np.bincount(bins.ravel())
    avg=lambda q:np.bincount(bins.ravel(),weights=q.ravel())/np.maximum(counts,1)
    return (np.arange(len(counts))+.5)*dx,avg(h),avg(ur),ur,ut
