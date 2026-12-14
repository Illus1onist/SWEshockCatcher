"""Measure fresh or archived fields using the same portable analysis code."""
from pathlib import Path
import argparse,json,re
import numpy as np
from lib.numerics import scalar,vector,exact_average,stoker,stoker_profile,radial
from lib.profiles import shear_average
STUDY=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--input',type=Path,default=STUDY/'generated/runs')
parser.add_argument('--input-index',type=Path,help='Optional external id-to-case index for archived evidence')
parser.add_argument('--out',type=Path,default=STUDY/'generated/analysis')
parser.add_argument('--require-all',action='store_true')
args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=True)
index=json.loads(args.input_index.read_text()) if args.input_index else {}
rows=json.loads((STUDY/'manifest.json').read_text())
metrics={};snapshots={};fields={};profiles={}
key=lambda rid,name:rid.replace('/','--')+'__'+name
for r in rows:
    rid=r['id'];p=Path(index[rid]) if rid in index else args.input/rid
    log=p/'log.SWEshockFoam'
    if not log.exists() or not log.read_text().strip().endswith('End'):
        if args.require_all:raise RuntimeError('Missing End: '+rid)
        continue
    times=[]
    for td in p.iterdir():
        try:tt=float(td.name)
        except ValueError:continue
        if (td/'h').is_file():times.append((tt,td))
    t,final=max(times)
    assert abs(t-r['time'])<1e-10,(rid,t,r['time'])
    n=r['nx']*r['ny'];h=scalar(final/'h',n);hu=vector(final/'hU',n);h0=scalar(p/'0/h',n)
    assert h.min()>0,rid
    m=dict(id=rid,group=r['group'],h_min=float(h.min()),h_max=float(h.max()),time=t,n_cells=n)
    if (p/'resources.txt').exists():
        resource=(p/'resources.txt').read_text()
        num=lambda label:float(re.search(re.escape(label)+r':\s*([\d.]+)',resource)[1])
        elapsed=re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)',resource)[1]
        wall=0.
        for component in elapsed.split(':'):wall=wall*60+float(component)
        m.update(cpu_hours=(num('User time (seconds)')+num('System time (seconds)'))/3600,
                 peak_rss_MiB=num('Maximum resident set size (kbytes)')/1024,solver_wall_seconds=wall)
    case=r.get('case',r.get('kind'))
    is_shear=(case or '').startswith('shear') or r.get('kind')=='time'
    if is_shear:
        ny=r['ny'];V=r.get('V',.5);smooth=r.get('smooth',r.get('kind')=='time')
        y=-1+(np.arange(ny)+.5)*2/ny
        u=(hu[:,0]/h).reshape(ny,r['nx'])
        exact=shear_average(np.linspace(-1,1,ny+1),t,V,smooth)
        m.update(L1_u=float(abs(u-exact[:,None]).mean()),L1_scaled=float(abs(u-exact[:,None]).mean()/2),
                 h_error=float(abs(h-1).max()),v_error=float(abs(hu[:,1]/h-V).max()),mass_relative=float(h.sum()/h0.sum()-1))
        profiles[key(rid,'x')]=y;profiles[key(rid,'u')]=u.mean(axis=1);profiles[key(rid,'exact_u')]=exact
    elif r['ny']==1:
        x0=r.get('x0',0.);x1=r.get('x1',10.)
        dx=(x1-x0)/r['nx'];x=x0+(np.arange(n)+.5)*dx;u=hu[:,0]/h
        w=x if case in ['radial1D','lake'] else np.ones(n)
        tv=[float(abs(np.diff(scalar(td/'h',n))).sum()) for _,td in times]
        m.update(TV_h=float(abs(np.diff(h)).sum()),TV_u=float(abs(np.diff(u)).sum()),
                 TV_initial=float(abs(np.diff(h0)).sum()),TV_max_saved=max(tv),
                 mass_relative=float(np.dot(h,w)/np.dot(h0,w)-1))
        if m['TV_initial']>0:m['TV_growth_max_saved_percent']=100*(m['TV_max_saved']/m['TV_initial']-1)
        profiles[key(rid,'x')]=x;profiles[key(rid,'h')]=h;profiles[key(rid,'u')]=u
        if rid=='matrix/radial1D__vanleer_ssprk2':
            for tt,td in times:
                if any(abs(tt-want)<1e-12 for want in [.5,1.,2.]):
                    ht=scalar(td/'h',n);hut=vector(td/'hU',n)
                    suffix=f'{tt:g}'.replace('.','p')
                    profiles[key(rid,'h_t'+suffix)]=ht;profiles[key(rid,'u_t'+suffix)]=hut[:,0]/ht
        if case in ['pipe1D','pipe1D_dry','pipe1D_nearly']:
            hr=.001 if case=='pipe1D_nearly' else .1;dry=case=='pipe1D_dry'
            exact=exact_average(np.linspace(x0,x1,n+1),t,dry,hr)
            m['L1_h']=float(abs(h-exact).mean());m['L1_scaled']=m['L1_h']
            profiles[key(rid,'exact_h')]=exact
            if not dry:
                hp,up,cs=stoker(1.,hr);mask=(x>cs*t-50*dx)&(x<cs*t+5*dx)
                m['overshoot_percent']=float(100*(h[mask].max()/hp-1))
                def crossing(level):
                    hits=np.where((h[:-1]>=level)&(h[1:]<level)&(abs(x[:-1]-cs*t)<50*dx))[0]
                    if not len(hits):return None
                    i=hits[np.argmin(abs(x[hits]-cs*t))]
                    return x[i]+(level-h[i])*dx/(h[i+1]-h[i])
                a,b=crossing(hr+.9*(hp-hr)),crossing(hr+.1*(hp-hr))
                m['shock_width_cells']=None if a is None or b is None else float((b-a)/dx)
            else:
                for eps in [1e-4,1e-6,1e-8]:m['front_'+str(eps)]=float(x[np.where(h>eps)[0][-1]])
        if case=='lake':m.update(h_error=float(abs(h-r['h_equilibrium']).max()),hu_error=float(abs(hu).max()))
    else:
        nx=r['nx'];length=10. if r.get('kind')=='benchmark' else 20.;dx=length/nx
        x=-length/2+(np.arange(nx)+.5)*dx
        hh=h.reshape(nx,nx);vv=hu.reshape(nx,nx,3)
        rr,hm,um,ur,ut=radial(x,hh,vv,dx)
        m.update(h_max_radial=float(hm.max()),ur_max_raw=float(ur.max()),ut_max_abs=float(abs(ut).max()),
                 ut_rms=float(np.sqrt(np.mean(ut*ut))),mass_relative=float(h.sum()/h0.sum()-1),
                 symmetry_x=float(abs(hh-hh[:,::-1]).max()),symmetry_y=float(abs(hh-hh[::-1,:]).max()),symmetry_transpose=float(abs(hh-hh.T).max()))
        for name,val in [('r',rr),('hm',hm),('um',um),('x',x),('hcut',hh[nx//2,:])]:profiles[key(rid,name)]=val
        if rid in ['matrix/radial2D__vanleer_ssprk2','convergence/radial2D__N400']:
            profiles[key(rid,'hmap')]=hh;profiles[key(rid,'utmap')]=ut
    metrics[rid]=m;fields[rid]=(h,hu,h0);snapshots[rid]=r

def fit_points(points):
    for i in range(len(points)-1):
        a,b=points[i:i+2]
        a['p_next']=float(np.log(a['error']/b['error'])/np.log(a['step']/b['step'])) if min(a['error'],b['error'])>1e-14 else None
    if points:points[-1]['p_next']=None
    fit=[p for p in points if p['error']>1e-14][-3:]
    return None if len(fit)<2 else float(np.polyfit(np.log([p['step'] for p in fit]),np.log([p['error'] for p in fit]),1)[0])
orders=[]
for case in ['pipe1D','pipe1D_dry','pipe1D_nearly','shear_moving','shear_smooth','radial1D','radial2D','shear_stationary']:
    relevant=sorted([r for r in rows if r['group']=='convergence' and r['case']==case and r['id'] in fields],key=lambda r:r['n'])
    points=[];lookup={r['n']:r for r in relevant};kind='self' if case in ['radial1D','radial2D'] else 'exact'
    for r in relevant:
        n=r['n'];rid=r['id']
        if kind=='exact':e=metrics[rid]['L1_scaled']
        else:
            if 2*n not in lookup:continue
            fine=lookup[2*n];h,hu,h0=fields[rid];hf,huf,hf0=fields[fine['id']]
            if case=='radial1D':
                rf=(np.arange(2*n)+.5)*r['dx']/2;wf=rf.reshape(n,2)
                restricted=(hf.reshape(n,2)*wf).sum(axis=1)/wf.sum(axis=1)
                init=(hf0.reshape(n,2)*wf).sum(axis=1)/wf.sum(axis=1)
                rc=(np.arange(n)+.5)*r['dx'];e=float(np.dot(abs(h-restricted),rc)/rc.sum())
            else:
                restricted=hf.reshape(n,2,n,2).mean(axis=(1,3));init=hf0.reshape(n,2,n,2).mean(axis=(1,3))
                h=h.reshape(n,n);h0=h0.reshape(n,n);e=float(abs(h-restricted).mean())
            assert abs(init-h0).max()<5e-11
        points.append(dict(n=n,step=r['dx'],error=e))
    orders.append(dict(case=case,kind=kind,points=points,p_fit=fit_points(points)))

time_rows=sorted([r for r in rows if r.get('kind')=='time' and r['id'] in fields],key=lambda r:-r['dt'])
time_study={}
if len(time_rows)>=2:
    ref=time_rows[-1];hr,hur,_=fields[ref['id']];ur=hur[:,0]/hr;points=[]
    for r in time_rows:
        # Verify fixed dt from the complete step log, not just controlDict.
        p=Path(index[r['id']]) if r['id'] in index else args.input/r['id']
        steps=re.findall(r'^t=(\S+) dt=(\S+)',(p/'log.SWEshockFoam').read_text(),re.M)
        assert len(steps)==round(r['time']/r['dt']),(r['id'],len(steps))
        assert all(abs(float(dt)-r['dt'])<1e-12 for _,dt in steps)
        if r==ref:continue
        h,hu,_=fields[r['id']];e=float(abs(hu[:,0]/h-ur).mean()/2)
        points.append(dict(step=r['dt'],error=e,n_steps=len(steps)))
    time_study=dict(reference_dt=ref['dt'],mesh=[2,100],points=points,p_fit=fit_points(points))

benchmark={}
bid='extra/benchmark_2to1_vanleer'
if bid in fields:
    n=300;dx=10/n;x=-5+(np.arange(n)+.5)*dx;X,Y=np.meshgrid(x,x);R=np.hypot(X,Y)
    h,hu,_=fields[bid];h=h.reshape(n,n);hu=hu.reshape(n,n,3)
    ur=(hu[:,:,0]*X+hu[:,:,1]*Y)/(R*h)
    bins=np.floor(R/.05).astype(int);counts=np.bincount(bins.ravel());rr=(np.arange(len(counts))+.5)*.05
    avg=lambda q:np.bincount(bins.ravel(),weights=q.ravel())/np.maximum(counts,1)
    hm=avg(h);um=avg(ur);profiles[key(bid,'bench_r')]=rr;profiles[key(bid,'bench_h')]=hm;profiles[key(bid,'bench_u')]=um
    benchmark['ours']=dict(h_min_raw=float(h.min()),h_max_raw=float(h.max()),h_max_radial=float(hm.max()),u_max_radial=float(um.max()),time=snapshots[bid]['time'])
    for tag in ['clawpack_2to1_clean','clawpack_2to1_clean_roe']:
        cp=np.load(STUDY/'references/clawpack'/(tag+'.npz'))
        transpose=np.ptp(cp['X'][0,:])<1e-8
        canon=lambda a:a.T if transpose else a
        assert np.allclose(canon(cp['X']),X) and np.allclose(canon(cp['Y']),Y)
        ch=canon(cp['h']);cu=canon(cp['ur'])*np.sqrt(9.81)
        cmh=avg(ch);cmu=avg(cu);mask=rr<=4
        benchmark[tag]=dict(L1_h_raw=float(abs(h-ch).mean()),L1_ur_raw=float(abs(ur-cu).mean()),
            L1_h_radial=float(abs(hm[mask]-cmh[mask]).mean()),L1_ur_radial=float(abs(um[mask]-cmu[mask]).mean()),
            h_max_radial=float(cmh.max()),u_max_radial=float(cmu.max()))
        profiles[key(tag,'r')]=rr;profiles[key(tag,'h')]=cmh;profiles[key(tag,'u')]=cmu

for name,value in [('measurements',metrics),('mesh_orders',orders),('time_orders',time_study),('benchmark',benchmark)]:
    (args.out/(name+'.json')).write_text(json.dumps(value,indent=2,allow_nan=False))
np.savez_compressed(args.out/'figure_data.npz',**profiles)
print(json.dumps(dict(cases_measured=len(metrics),mesh_orders={c['case']:c['p_fit'] for c in orders},time_order=time_study.get('p_fit'),benchmark=benchmark)))
