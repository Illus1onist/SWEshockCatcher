"""Regenerate English manuscript figures and numeric LaTeX tables from data."""
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FixedFormatter,NullFormatter
from matplotlib.patches import Circle,Rectangle
STUDY=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--data',type=Path,default=STUDY/'data');p.add_argument('--report',type=Path,default=STUDY.parent/'report_final');a=p.parse_args()
FIG=a.report/'figures';TAB=a.report/'tables';FIG.mkdir(parents=True,exist_ok=True);TAB.mkdir(exist_ok=True)
M=json.loads((a.data/'measurements.json').read_text());C=json.loads((a.data/'mesh_orders.json').read_text());T=json.loads((a.data/'time_orders.json').read_text());B=json.loads((a.data/'benchmark.json').read_text());P=np.load(a.data/'figure_data.npz')
key=lambda rid,name:rid.replace('/','--')+'__'+name
get=lambda rid,name:P[key(rid,name)]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
    fig.tight_layout(rect=(0,0,1,.92) if name=='limiter_profiles' else None)
    fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight');fig.savefig(FIG/(name+'.png'),dpi=160,bbox_inches='tight');plt.close(fig)
def decorate(ax,xlabel,ylabel):ax.set(xlabel=xlabel,ylabel=ylabel);ax.grid(alpha=.22)
def sci(x,digits=3):
    if x is None:return '--'
    if x==0:return '0'
    if abs(x)>=.01 and abs(x)<1000:return f'{x:.{digits}g}'
    b,e=f'{x:.{digits-1}e}'.split('e');return '$'+b+r'\times10^{'+str(int(e))+'}$'
def table(name,headers,rows,align=None):
    align=align or ('l'+'r'*(len(headers)-1))
    text='\\begin{tabular}{@{}'+align+'@{}}\n\\toprule\n'+' & '.join(headers)+'\\\\\n\\midrule\n'
    text+='\n'.join(' & '.join(str(v) for v in row)+r'\\' for row in rows)+'\n\\bottomrule\n\\end{tabular}\n'
    (TAB/(name+'.tex')).write_text(text)

# Computational geometry, drawn from the actual domains and initial depths.
fig,ax=plt.subplots(1,2,figsize=(10,3.8))
ax[0].fill_between([-10,0],[1,1],color='#56b4e9',alpha=.6);ax[0].fill_between([0,10],[.1,.1],color='#56b4e9',alpha=.35)
ax[0].plot([-10,0,0,10],[1,1,.1,.1],color='#0072b2');ax[0].axvline(0,color='k',ls=':');ax[0].set(xlim=(-10,10),ylim=(0,1.3),xlabel='x [m]',ylabel='Initial depth [m]',title='Planar dam: 1 : 0.1 (wet)')
ax[0].text(-7,.65,'hL = 1 m');ax[0].text(3,.3,'hR = 0.1 m');ax[0].text(0,1.15,'dam',ha='center')
ax[1].add_patch(Rectangle((-10,-10),20,20,facecolor='#e4f2f7',edgecolor='k'));ax[1].add_patch(Circle((0,0),1,facecolor='#0072b2'))
ax[1].annotate('R0 = 1 m; hin = 1 m',xy=(.7,.7),xytext=(2,5),arrowprops={'arrowstyle':'->'},fontsize=9)
ax[1].text(-8,-7,'hout = 0.1 m',fontsize=9);ax[1].set(aspect='equal',xlim=(-10.5,10.5),ylim=(-10.5,10.5),xlabel='x [m]',ylabel='y [m]',title='Radial dam: slip outer walls')
save(fig,'setup')

# Whole profiles and shock/front details; every line is a saved field.
variants=[('bj_euler','BJ / Euler','#999999','-'),('bj_ssprk2','BJ / SSPRK2','#0072b2','--'),('minmod_ssprk2','minmod / SSPRK2','#e69f00','-.'),('vanleer_ssprk2','van Leer / SSPRK2','#d55e00','-')]
fig,axs=plt.subplots(3,2,figsize=(9,8))
for row,case in enumerate(['pipe1D','pipe1D_dry','pipe1D_nearly']):
    for var,label,color,ls in variants:
        rid='matrix/'+case+'__'+var;x=get(rid,'x');h=get(rid,'h')
        for ax in axs[row]:ax.plot(x,h,label=label,color=color,ls=ls,lw=1.3)
    exact=get('matrix/'+case+'__vanleer_ssprk2','exact_h')
    for ax in axs[row]:ax.plot(x,exact,'k:',label='Exact cell averages',lw=1.3);decorate(ax,'x [m]','h [m]')
    axs[row,0].set_title(['Wet, t = 1 s','Dry, t = 1 s','Nearly dry, t = 16.5 s'][row])
    axs[row,0].set_xlim([(-4,5),(-4,7),(-60,90)][row]);axs[row,1].set_title('Front detail')
    axs[row,1].set_xlim([(3.04,3.15),(5.4,6.6),(76.5,78.2)][row]);axs[row,1].set_ylim([(.09,.435),(-.0001,.008),(.001,.078)][row])
handles,labels=axs[0,0].get_legend_handles_labels();fig.legend(handles,labels,ncol=3,loc='upper center',fontsize=9,bbox_to_anchor=(.5,1.03));fig.subplots_adjust(top=.9)
save(fig,'limiter_profiles')

# A single common log-log mesh plot, exact errors distinguished from self differences.
names=['Wet dam','Dry dam','Nearly dry dam','Moving contact','Smooth shear','Radial 1D (D)','Radial 2D (D)']
colors=['#0072b2','#d55e00','#009e73','#cc79a7','#000000','#e69f00','#56b4e9'];marks=['o','s','^','D','P','v','X']
fig,ax=plt.subplots(figsize=(8,5.5))
for c,name,col,mark in zip(C[:7],names,colors,marks):
    pts=c['points'];label=f"{name}: p={c['p_fit']:.2f}"
    if c['case']=='radial2D':label+=f" (last {pts[-2]['p_next']:.2f})"
    ax.loglog([v['step'] for v in pts],[v['error'] for v in pts],color=col,marker=mark,ls='--' if c['kind']=='self' else '-',label=label,ms=5)
xx=np.array([.005,.05]);ax.loglog(xx,.003*xx,':',color='#777',label='slope 1');ax.loglog(xx,.03*xx**2,'-.',color='#777',label='slope 2')
decorate(ax,'Mesh spacing [m] (dy for shear)','Scaled mean L1 error E or self difference D');ax.legend(fontsize=8,loc='lower right');ax.grid(which='both',alpha=.15)
ax.set_title('van Leer + SSPRK2, configured CFL = 0.1');save(fig,'mesh_convergence')

fig,axs=plt.subplots(1,2,figsize=(9,3.8));pts=T['points'];dt=np.array([v['step'] for v in pts]);err=np.array([v['error'] for v in pts])
axs[0].loglog(dt,err,'o-',color='#0072b2',label=f"measured p = {T['p_fit']:.2f}");axs[0].loglog(dt,err[0]*(dt/dt[0])**2,'k:',label='slope 2');axs[0].legend(fontsize=9)
for ax in axs:ax.grid(which='both',alpha=.2);ax.set_xlabel('Fixed time step [s]')
axs[0].set(ylabel='Mean |u(dt) - u(dt_ref)| / 2',title='Temporal self difference, fixed mesh')
axs[0].xaxis.set_major_locator(FixedLocator([.0002,.0004,.0008,.0016]))
axs[0].xaxis.set_major_formatter(FixedFormatter(['2e-4','4e-4','8e-4','1.6e-3']))
axs[0].xaxis.set_minor_formatter(NullFormatter())
time_rows=[r for r in json.loads((STUDY/'manifest.json').read_text()) if r.get('kind')=='time'];time_rows.sort(key=lambda r:r['dt'])
axs[1].loglog([r['dt'] for r in time_rows],[M[r['id']]['L1_scaled'] for r in time_rows],'s-',color='#d55e00');axs[1].set(ylabel='Mean |u - exact cell average| / 2',title='Spatial error remains as dt decreases')
save(fig,'time_convergence')

fig,axs=plt.subplots(2,2,figsize=(9,6.4))
for col,(mode,V) in enumerate([('stationary',0.),('moving',.5)]):
    ax=axs[0,col];s=V*.2;ax.axhspan(-1,s,color='#0072b2',alpha=.3);ax.axhspan(s,1,color='#d55e00',alpha=.3);ax.axhline(s,color='k')
    for yy in [-.6,.6]:
        u=1 if yy>s else -1;ax.annotate('',xy=(.5+.25*u,yy+.25*V),xytext=(.5-.12*u,yy-.12*V),arrowprops={'arrowstyle':'->','lw':1.8})
    ax.text(.5,.85,'u = +1 m/s',ha='center',fontsize=9);ax.text(.5,-.88,'u = -1 m/s',ha='center',fontsize=9)
    ax.set(aspect='equal',xlim=(0,1),ylim=(-1,1),xlabel='x [m]',ylabel='y [m]',title=f'V = {V:g} m/s; interface y = {s:g} m')
    ax=axs[1,col]
    for flux,color in [('hll','#0072b2'),('hllc','#e69f00')]:
        rid='shear_control/'+mode+'__'+flux;ax.plot(get(rid,'x'),get(rid,'u'),label=flux.upper()+' / minmod',color=color)
    rid='convergence/shear_'+mode+'__N100';ax.plot(get(rid,'x'),get(rid,'u'),color='#d55e00',ls='--',label='HLLC / van Leer')
    ax.plot(get(rid,'x'),get(rid,'exact_u'),'k:',label='Exact cell average');decorate(ax,'y [m]','u [m/s]');ax.set_xlim(-.25,.35);ax.legend(fontsize=8)
save(fig,'shear')

rid='matrix/radial1D__vanleer_ssprk2';x=get(rid,'x');fig,axs=plt.subplots(1,2,figsize=(9,3.8))
for tt,col in [(.5,'#0072b2'),(1.,'#009e73'),(2.,'#d55e00')]:
    suf=f'{tt:g}'.replace('.','p');axs[0].plot(x,get(rid,'h_t'+suf),label=f't = {tt:g} s',color=col);axs[1].plot(x,get(rid,'u_t'+suf),label=f't = {tt:g} s',color=col)
for ax,ylabel in zip(axs,['h [m]','radial velocity [m/s]']):decorate(ax,'r [m]',ylabel);ax.set_xlim(0,7);ax.legend(fontsize=9)
save(fig,'radial_evolution')

rid='matrix/radial2D__vanleer_ssprk2';fig,axs=plt.subplots(2,2,figsize=(9,7))
im=axs[0,0].imshow(get(rid,'hmap'),origin='lower',extent=(-10,10,-10,10),vmin=0,vmax=.24,cmap='viridis');fig.colorbar(im,ax=axs[0,0],label='h [m]',shrink=.8)
im=axs[0,1].imshow(get(rid,'utmap'),origin='lower',extent=(-10,10,-10,10),vmin=-.06,vmax=.06,cmap='RdBu_r');fig.colorbar(im,ax=axs[0,1],label='tangential velocity [m/s]',shrink=.8)
for ax in axs[0]:ax.set(xlim=(-6.3,6.3),ylim=(-6.3,6.3),xlabel='x [m]',ylabel='y [m]')
axs[0,0].set_title('Depth, 400 x 400, t = 2 s');axs[0,1].set_title('Angular grid artefacts')
for name,label,col,ls in [('bj_euler','2D BJ / Euler','#999','--'),('vanleer_ssprk2','2D van Leer / SSPRK2','#d55e00','-')]:
    rrid='matrix/radial2D__'+name;axs[1,0].plot(get(rrid,'r'),get(rrid,'hm'),label=label,color=col,ls=ls);axs[1,1].plot(get(rrid,'r'),get(rrid,'um'),label=label,color=col,ls=ls)
ref='matrix/radial1D__vanleer_ssprk2'
for ax,q,label in [(axs[1,0],'h','h [m]'),(axs[1,1],'u','radial velocity [m/s]')]:
    ax.plot(get(ref,'x'),get(ref,q),'k:',label='1D radial, 2000 cells');decorate(ax,'r [m]',label);ax.set_xlim(0,7);ax.legend(fontsize=8)
save(fig,'radial_fields')

fig,axs=plt.subplots(2,2,figsize=(9,6.2));bid='extra/benchmark_2to1_vanleer'
for tag,label,col,ls in [('clawpack_2to1_clean','Clawpack HLLE / MC','#0072b2','--'),('clawpack_2to1_clean_roe','Clawpack Roe / MC','#009e73',':'),(bid,'SWE van Leer / SSPRK2','#d55e00','-')]:
    rr=get(tag,'bench_r' if tag==bid else 'r');hh=get(tag,'bench_h' if tag==bid else 'h');uu=get(tag,'bench_u' if tag==bid else 'u')
    for row in range(2):axs[row,0].plot(rr,hh,label=label,color=col,ls=ls);axs[row,1].plot(rr,uu,label=label,color=col,ls=ls)
for row in range(2):
    for col in range(2):decorate(axs[row,col],'r [m]','h [m]' if col==0 else 'radial velocity [m/s]');axs[row,col].legend(fontsize=8)
axs[0,0].set_xlim(0,4);axs[0,1].set_xlim(0,4);axs[1,0].set(xlim=(3.1,3.7),ylim=(.98,1.18));axs[1,1].set(xlim=(3.1,3.7),ylim=(-.01,.5))
save(fig,'benchmark')

# Tables are generated, never manually transcribed.
names={'bj':'BJ','minmod':'minmod','mm13':'GM 1.3','mm15':'GM 1.5','vanleer':'van Leer'}
rows=[]
for it in ['euler','ssprk2']:
    for label in names:
        rid='matrix/pipe1D__'+label+'_'+it;m=M[rid]
        rows.append([names[label], 'Euler' if it=='euler' else 'SSPRK2',sci(m['L1_h']),sci(m['overshoot_percent']),f"{m['TV_growth_max_saved_percent']:.3f}",f"{m['shock_width_cells']:.2f}"])
table('limiter_wet',['Limiter','Time','$E_h$ [m]',r'Peak [\%]',r'$\Delta TV_{\max}$ [\%]','Width [cells]'],rows, 'llrrrr')
rows=[]
for case,label in [('pipe1D','Wet'),('pipe1D_dry','Dry'),('pipe1D_nearly','Nearly dry')]:
    rows.append([label]+[sci(M['matrix/'+case+'__'+v]['L1_h']) for v in ['bj_ssprk2','minmod_ssprk2','vanleer_ssprk2']])
table('planar_errors',['Case','BJ / SSPRK2','minmod / SSPRK2','van Leer / SSPRK2'],rows)
english=['Wet dam','Dry dam','Nearly dry dam','Moving contact','Smooth shear','Radial 1D','Radial 2D','Stationary contact']
rows=[]
for c,label in zip(C,english):
    ps=[v['p_next'] for v in c['points'] if v['p_next'] is not None]
    rows.append([label,'$D_h$' if c['kind']=='self' else '$E_u$' if 'shear' in c['case'] else '$E_h$', '--' if c['p_fit'] is None else f"{c['p_fit']:.3f}",'--' if not ps else f'{ps[-1]:.3f}'])
table('mesh_orders',['Case','Metric','Fit $p$','Finest local $p$'],rows,'llrr')
table('time_orders',[r'$\Delta t$ [s]','Steps','$D_t$','Local $p$'],[[sci(v['step']),v['n_steps'],sci(v['error']),'--' if v['p_next'] is None else f"{v['p_next']:.3f}"] for v in T['points']])
table('shear_errors',['Contact','HLL / minmod','HLLC / minmod','HLLC / van Leer'],[[label,sci(M['shear_control/'+mode+'__hll']['L1_u']),sci(M['shear_control/'+mode+'__hllc']['L1_u']),sci(M['convergence/shear_'+mode+'__N100']['L1_u'])] for mode,label in [('stationary','Stationary'),('moving','Moving')]])
rows=[]
for v,label in [('bj_euler','BJ / Euler'),('minmod_ssprk2','minmod / SSPRK2'),('vanleer_ssprk2','van Leer / SSPRK2')]:
    m=M['matrix/radial2D__'+v];rows.append([label,f"{m['h_min']:.5f}",f"{m['h_max']:.5f}",f"{m['ut_rms']:.5f}",sci(m['mass_relative'])])
table('radial_metrics',['Method',r'$h_{\min}$ [m]',r'$h_{\max}$ [m]',r'RMS $u_\theta$ [m/s]',r'$\Delta M/M$'],rows)
rows=[]
for tag,label in [('clawpack_2to1_clean','HLLE / MC'),('clawpack_2to1_clean_roe','Roe / MC')]:
    r=B[tag];rows.append([label,sci(r['L1_h_radial']),sci(r['L1_ur_radial']),f"{100*(B['ours']['u_max_radial']/r['u_max_radial']-1):.2f}"])
table('benchmark',['Clawpack reference','$D_h$ [m]','$D_{u_r}$ [m/s]',r'Peak $u_r$ diff. [\%]'],rows)
rows=[]
for rid,label in [('extra/time_2p5e-05',r'Smooth shear, $2\times100$'),('extra/resource_radial_100','Radial, $100^2$'),('extra/resource_radial_200','Radial, $200^2$'),('extra/benchmark_2to1_vanleer','Benchmark, $300^2$')]:
    m=M[rid];rows.append([label,'1',f"{m['solver_wall_seconds']:.2f}",sci(m['cpu_hours']),f"{m['peak_rss_MiB']:.1f}"])
table('resources',['Case','Processes','Wall [s]','CPU-hours','RSS [MiB]'],rows)
print('Created eight English figures (PDF/PNG) and eight numeric TeX tables')
