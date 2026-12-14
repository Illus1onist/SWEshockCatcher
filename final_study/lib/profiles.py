import numpy as np

def smooth_primitive(s,a=.25):
    z=np.clip((s+a)/(2*a),0.,1.)
    middle=2*a*(2*z**6-6*z**5+5*z**4-z)
    return np.where(s < -a,-(s+a),np.where(s>a,s-a,middle))

def shear_average(edges,t,V,smooth=False):
    if smooth:
        return np.diff(smooth_primitive(edges-V*t))/np.diff(edges)
    return 2*np.clip((edges[1:]-V*t)/np.diff(edges),0,1)-1

def circle_fractions(n,R=1.,length=20.):
    edges=np.linspace(-length/2,length/2,n+1)
    X,Y=np.meshgrid(edges,edges)
    x=np.minimum(abs(X),R)
    y=np.minimum(abs(Y),R)
    a=np.sqrt(np.maximum(R*R-y*y,0))
    def integral(t):
        return .5*(t*np.sqrt(np.maximum(R*R-t*t,0))+R*R*np.arcsin(np.clip(t/R,0,1)))
    area=y*np.minimum(x,a)+np.where(x>a,integral(x)-integral(a),0)
    signed=np.sign(X)*np.sign(Y)*area
    cell_area=np.diff(np.diff(signed,axis=0),axis=1)
    dx=length/n
    fraction=cell_area/(dx*dx)
    assert fraction.min()>-1e-9 and fraction.max()<1+1e-9
    fraction=np.clip(fraction,0,1)
    assert abs(float(fraction.sum()*dx*dx)-np.pi*R*R)<1e-9
    return fraction
