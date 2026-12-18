"""Input photometry and barycentric epochs. No online ephemeris required."""
import numpy as np,pandas as pd,erfa
from pathlib import Path
DSEC=86400.
J0=2459000.
RA0=299.3942071565
DE0=25.2672322644
AU=149597870700.
CL=299792458.
def direction(ra,dec):
 a=np.radians(ra);b=np.radians(dec)
 return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
def bary(mjd,ra=RA0,dec=DE0,loc=(-116.85978,33.35715,1706.)):
 # Input is the UTC midpoint. UTC -> TAI -> TT -> TDB.
 # Approximate UT1 by UTC only for terrestrial rotation. Its effect on the light time is below 2 microseconds.
 jd1=2400000.5
 a,b=erfa.utctai(jd1,mjd)
 a,b=erfa.taitt(a,b)
 lon,lat=np.radians(loc[:2])
 site=erfa.gd2gc(1,lon,lat,loc[2])
 dt=erfa.dtdb(a,b,mjd%1.,lon,np.hypot(*site[:2])/1.e3,site[2]/1.e3)
 u,t=erfa.tttdb(a,b,dt)
 hp,bp=erfa.epv00(u,t)
 rot=erfa.c2t06a(a,b,jd1,mjd,0.,0.)
 pos=np.einsum('nji,j->ni',rot,site)
 lt=(bp['p']*AU+pos)@direction(ra,dec)/CL
 return (u-J0)+t+lt/DSEC
def gaia_time(tc):
 u,t=erfa.tcbtdb(2455197.5,np.asarray(tc))
 return (u-J0)+t

from scipy.optimize import brentq
import io,hashlib,json
S1='1834595731470345472'
S2='1834595697110606976'
def elements(path):
 a=json.loads((path/'radio.json').read_bytes())
 return a
def angle(t,p,pdot=True):
 n=(t+58999.5-p['tasc_mjd'])/p['period_days']
 return 2*np.pi*(n-.5*p['period_dot']*n*n if pdot else n)
def read_gaia(path,sid):
 x=pd.read_csv(path/(sid+'_tfull.csv'),dtype={'solution_id':str,'source_id':str,'transit_id':str})
 if x.empty or not x.source_id.eq(sid).fillna(False).all():raise ValueError('Gaia tfull source_id mismatch or empty table for '+sid)
 x=x[(x.g_flux>0)&(x.g_flux_error>0)&(x.g_n_obs>=5)].sort_values('g_obs_time').reset_index(drop=True)
 x['t']=gaia_time(x.g_obs_time.values)
 scale=x.g_flux.median()
 x['y']=(x.g_flux/scale-1.)*1000
 x['err']=np.hypot(x.g_flux_error/scale*1.e3,5.)
 if sid in (S1,S2):
  u=pd.read_csv(path/(sid+'_iad.csv'),dtype={'solution_id':str,'source_id':str,'transit_id':str})
  if u.empty or not u.source_id.eq(sid).fillna(False).all():raise ValueError('Gaia iad source_id mismatch or empty table for '+sid)
  x=x.merge(u[['transit_id','scan_pos_angle','blended','multipeak']],on='transit_id',how='left',validate='one_to_one')
  def scan(s):
   a=np.fromstring(s[1:-1],sep=',')
   return np.nanmedian(a) if np.isfinite(a).any() else np.nan
  x['pa']=np.deg2rad(np.array([scan(s) for s in x.scan_pos_angle]))
  x=x[x.pa.notna()].reset_index(drop=True)
 return x
def read_ztf(path):
 d=pd.read_csv(path/'ztf.csv',dtype={'oid':str})
 # The IRSA object here is the unresolved pair centered on the bright neighbor.
 # Restrict to that reference source and usable exposures before evaluating phases.
 d=d[(d.catflags==0)&d.magerr.between(.002,.08)&d.filtercode.isin(['zg','zr'])&(d.chi<3.5)&(abs(d.sharp)<.8)&(d.mag<19.7)].sort_values('magerr').drop_duplicates('expid')
 names='in_row_id in_ra in_dec expid filefracday field ccdid qid filtercode seeing maglimit airmass'.split()
 rows=[]
 for p in sorted(path.glob('meta*.tbl')):
  body=''.join(s for s in p.read_text('ascii').splitlines(keepends=True) if not s.startswith(('\\','|')))
  a=pd.read_csv(io.StringIO(body),names=names,sep=r'\s+',na_values='null')
  rows.append(a[['expid','seeing']])
 d=d.merge(pd.concat(rows).drop_duplicates('expid'),on='expid',how='inner')
 d=d[d.seeing.between(1.,4.5)].sort_values('mjd').reset_index(drop=True)
 d['t']=bary(d.mjd.values+d.exptime.values/172800.,299.3942071565,25.2672322644)
 d['y']=1000*(10**(-.4*(d.mag-d.groupby('oid').mag.transform('median')))-1)
 d['err']=np.hypot(d.magerr*1000*np.log(10)/2.5,10.)
 return d
def base(x,mode):
 cols=[np.ones(len(x))]
 if 'field' in x:
  cols=[]
  for key in sorted(x.oid.unique()):
   m=(x.oid==key).values.astype(float)
   cols.append(m)
   if mode!='simple' and m.sum()>15:
    seeing=x.seeing.values-2.2
    cols.extend([m*seeing**k for k in (1,2,3)])
    cols.extend([m*(x.airmass.values-1.),m*(x.magzp.values-26.)])
 elif 'pa' in x and mode!='simple':
  for k in (2,4,6,8) if mode=='extended' else (2,4):
   cols.extend([np.sin(k*x.pa.values),np.cos(k*x.pa.values)])
 return np.column_stack(cols)
def signals(x,p,mode='primary'):
 u=angle(x.t.values,p,mode!='fixed_P')
 if 'phase_draw' in x:u=u+2*np.pi*x.phase_draw.values
 # Positive cosine at 2f describes quadrature maxima at ascending and descending nodes.
 # Heating of the facing hemisphere peaks when the pulsar lies closest to the observer.
 return np.column_stack([np.cos(2*u),np.sin(2*u),-np.sin(u),np.cos(u)])
def regress(X,y,err,t,clip=True):
 ok=np.ones(len(y),bool)
 for it in range(4):
  L=X[ok]/err[ok,None]
  b=np.linalg.lstsq(L,y[ok]/err[ok],rcond=None)[0]
  r=y-X@b
  if not clip or it==3:break
  scale=1.4826*np.median(np.abs(r[ok]-np.median(r[ok])))
  cut=abs(r)<4.2*np.maximum(err,scale)
  if (cut==ok).all():break
  ok=cut
 V=np.linalg.pinv(L.T@L)
 h=np.unique(np.floor(t[ok]).astype(int),return_inverse=True)[1]
 cls=np.zeros((h.max()+1,len(b)))
 np.add.at(cls,h,L*(r[ok]/err[ok])[:,None])
 cov=V@(cls.T@cls)@V*ok.sum()/(ok.sum()-len(b))*len(cls)/(len(cls)-1)
 return b,cov,ok,r
def estimate(x,p,mode='primary',y=None):
 X=base(x,mode)
 a=signals(x,p,mode)
 if y is None:y=x.y.values
 b,cov,ok,r=regress(np.column_stack([X,a]),y,x.err.values,x.t.values,mode!='unclipped')
 c=b[-4:]
 e=np.sqrt(np.diag(cov)[-4:])
 theta=np.arctan2(c[1],c[0])
 h=np.array([-c[1],c[0]])/np.sum(c[:2]**2)
 sig=np.sqrt(h@cov[-4:-2,-4:-2]@h)
 desc=dict(n=len(x),used=ok.sum(),ell=c[0],err=e[0],sn=c[0]/e[0],quad=c[1],qerr=e[1],heat=c[2],herr=e[2],cos1=c[3],cerr=e[3],shift_cycles=theta/(4*np.pi),shift_err=sig/(4*np.pi),rms=np.std(r[ok]))
 return desc,dict(b=b,cov=cov,ok=ok,base=X@b[:-4],pred=a@c,res=r)
def tables(path,p):
 d=read_ztf(path)
 return {'target':read_gaia(path,S1),'neighbor':read_gaia(path,S2),'zr':d[d.filtercode=='zr'].copy(),'zg':d[d.filtercode=='zg'].copy()}

def relative(path,p):
 f=pd.read_csv(path/'field.csv',dtype={'source_id':str})
 tar=f[f.source_id==S1].iloc[0]
 j=f[f.source_id==S2].iloc[0]
 cr=np.cos(np.deg2rad(tar.dec))
 x=3600*cr*(tar.ra-j.ra);y=3600*(tar.dec-j.dec)
 f['east']=3600*cr*(f.ra-tar.ra);f['north']=3600*(f.dec-tar.dec)
 f['radius']=np.hypot(f.east,f.north)
 f['radio_offset']=3600*np.hypot(cr*(f.ra-p['ra']),f.dec-p['dec'])
 frac=1/(1+10**(.4*(tar.g-j.g)))
 return f,dict(east=x,north=y,separation=np.hypot(x,y),mag_diff=tar.g-j.g,G_fraction=frac,position_angle_to_target=np.degrees(np.arctan2(x,y)),offset=f[f.source_id==S1].radio_offset.iloc[0],ruwe=tar.ruwe,parallax=tar.parallax,eplx=tar.parallax_error)
def physics(p,amplitude):
 # Binary pulsar mass function from projected pulsar orbit, not an optical single-lined mass function.
 tsun=1.3271244e20/CL**3
 P=p['period_days']*DSEC
 fm=4*np.pi**2*p['projected_seconds']**3/(tsun*P**2)
 rows=[]
 for m in (1.2,1.4,1.8,2.1):
  for i in [40,50,60,70,80,90]:
   sini=np.sin(np.deg2rad(i))
   c=brentq(lambda x:(x*sini)**3/(x+m)**2-fm,.001,4.)
   q=c/m
   frac=.49*q**(2./3)/(.6*q**(2./3)+np.log1p(q**(1./3)))
   a=(1.3271244e20*(m+c)*(P/2/np.pi)**2)**(1/3)/6.957e8
   for alpha in (1.1,1.3,1.6):
    signal=1000*alpha*frac**3/q*sini**2
    fill=(amplitude/signal)**(1/3)
    rows.append(dict(pulsar=m,inclination=i,companion=c,alpha=alpha,sep=a,lobe=frac*a,leading_ppt=signal,implied_fill=fill,implied_radius=fill*frac*a,compact_003_ppt=1000*alpha*(.03/a)**3/q*sini**2))
 return pd.DataFrame(rows),dict(mass_function_solar=fm,projected_pulsar_velocity_kms=2*np.pi*p['projected_seconds']*CL/P/1000,period_hr=P/3600)
def diagnostics(allx,p,fld):
 rows=[]
 def add(s,tag,subset,mode='primary'):
  result,details=estimate(subset,p,mode)
  rows.append(dict(source=s,test=tag,days_pre=np.floor(subset.t).nunique(),days_retained=np.unique(np.floor(subset.t.values[details['ok']])).size,**result))
 for source,x in allx.items():
  add(source,'primary',x)
  add(source,'without detrending',x,'simple')
  add(source,'constant period',x,'fixed_P')
  add(source,'no clipping',x,'unclipped')
  if 'pa' in x:
   add(source,'through eighth scan harmonic',x,'extended')
   add(source,'nine CCD estimates',x[x.g_n_obs==9])
   add(source,'early',x[x.t< -1000.])
   add(source,'late',x[x.t>=-1000.])
   # Exclude scans with a small *projected* separation along scan (one-dimensional window).
   sep=np.abs(np.sin(x.pa)*fld['east']+np.cos(x.pa)*fld['north'])
   add(source,'projected separation > 0.8 arcsec',x[sep>.8])
   add(source,'projected separation <= 0.8 arcsec',x[sep<=.8])
  else:
   cut=x.groupby(np.floor(x.t)).expid.transform('size')<=5
   add(source,'remove dense nights',x[cut])
   if source!='ztf':
    for k,d in x.groupby('field'):
     add(source,'field '+str(k),d)
 return pd.DataFrame(rows)
def residual_table(x,p,name):
 a,b=estimate(x,p)
 t=x.t.values
 return pd.DataFrame(dict(survey=name,t=t,phase=angle(t,p)/(2*np.pi)%1.,flux=x.y,err=x.err,used=b['ok'].astype(int),nuisance=b['base'],orbital=b['pred'],residual=b['res'],id=x.transit_id if 'transit_id' in x else x.expid,scan_pa_deg=np.degrees(x.pa) if 'pa' in x else np.nan,seeing=x.seeing if 'seeing' in x else np.nan))
def profile_clock(x,p):
 # Descriptive local period scan. Refits nuisance, fundamental and unrestricted double wave.
 # The detection statistic uses the fixed published radio clock, with no period chosen from this scan.
 X=base(x,'primary')
 w=1./x.err.values
 y=x.y.values*w
 def power(dt):
  h=p.copy();h['period_days']+=dt/DSEC
  M=np.column_stack([X,signals(x,h)])*w[:,None]
  z=y-M@np.linalg.lstsq(M,y,rcond=None)[0]
  return z@z
 sec=np.linspace(-2.2,2.2,221)
 return pd.DataFrame(dict(offset_s=sec,chi2=[power(t) for t in sec]))
def control(x,p,a=60.,n=1999):
 # Draw one independent phase offset per observing day. Preserve real values, intra-day cadence,
 # passband, scan orientations, flags, error estimates and all covariates.
 rng=np.random.default_rng(19572516)
 code=np.unique(np.floor(x.t.values),return_inverse=True)[1]
 truth,fit=estimate(x,p)
 rows=[]
 for j in range(n):
  test=x.copy()
  test['phase_draw']=rng.random(code.max()+1)[code]
  sample=estimate(test,p)[0]
  rows.append([j,sample['ell'],sample['err'],sample['sn']])
 d=pd.DataFrame(rows,columns=['trial','ell','err','sn'])
 passed=int((d.sn>=truth['sn']).sum())
 # Inject a new wave into the actual residuals after removing only the two fitted 2f coefficients.
 A=signals(x,p)
 sign=rng.choice([-1.,1.],size=code.max()+1)[code]
 y=fit['base']+A[:,2:]@fit['b'][-2:]+fit['res']*sign+a*A[:,0]
 inject=estimate(x,p,y=y)[0]
 return d,dict(exceed=passed,trials=n,largest_sn=d.sn.max(),plus_one=(passed+1.)/(n+1),injected=a,recovered=inject['ell'],err=inject['err'],sn=inject['sn'])

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ink='#17283d'
sea='#007979'
orange='#b4491c'
blue='#3158b3'
pale='#dbe3eb'
def initialize():
 plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':pale,'xtick.color':ink,'ytick.color':ink,'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlepad':11,'axes.labelpad':6,'legend.frameon':False,'savefig.dpi':135})
def finish(fig,out):
 fig.savefig(out,facecolor='white',bbox_inches='tight',pad_inches=.25)
 plt.close(fig)
def plot_phase(out,data,curve,p,mainrows,geom):
 initialize()
 f,axes=plt.subplots(3,1,figsize=(11.4,8.7),sharex=True)
 f.subplots_adjust(left=.095,right=.98,bottom=.092,top=.83,hspace=.41)
 f.text(.095,.947,'PSR J1957+2516   /   Two optical maxima per radio orbit',fontsize=18,weight='bold')
 f.text(.095,.905,'Published radio ephemeris     |     Orbital period 5.71547 h     |     Grey lines mark quadratures at the two nodes',color=sea,fontsize=11)
 for ax,k,label,col,h in zip(axes,('target','neighbor','ztf'),('Gaia G at the pulsar position','Gaia G at the brighter neighbor, 1.30 arcsec away','ZTF g and r at the unresolved pair'),(sea,blue,orange),(16,16,20)):
  u=curve[(curve.survey==k)&(curve.used==1)]
  a=mainrows.loc[k]
  ph=u.phase.to_numpy()
  dy=(u.flux-u.nuisance).to_numpy()
  w=1/u.err.to_numpy()**2
  x=np.linspace(-.11,1.11,450)
  t=x*2*np.pi
  y=a.ell*np.cos(2*t)+a.quad*np.sin(2*t)-a.heat*np.sin(t)+a.cos1*np.cos(t)
  for v in (0.,.5,1.):ax.axvline(v,lw=1.1,color='#9aacbf',ls='--')
  ax.axhline(0,color=pale,zorder=0)
  if k=='target':
   m=u.err.to_numpy()<100
   ax.scatter(ph[m],dy[m],s=11,color=col,alpha=.30,edgecolors='none')
  ax.plot(x,y,lw=1.8,color=ink)
  for j in range(h):
   m=np.floor(ph*h).astype(int)==j
   if m.sum()<2:continue
   v=np.average(dy[m],weights=w[m])
   # Descriptive bin uncertainty from the observed weighted scatter.
   err=np.sqrt(np.sum((w[m]*(dy[m]-v))**2))/np.sum(w[m])
   ax.errorbar(np.average(ph[m],weights=w[m]),v,yerr=err,fmt='o',ms=5,lw=1.3,capsize=2,color=col)
  ax.set(xlim=(-.045,1.045),ylabel='Flux  (ppt)')
  ax.grid(axis='y',color=pale,alpha=.6)
  ax.set_title(label,loc='left',size=11,color=ink)
  ax.set_title('2f cosine   %+.2f ± %.2f ppt'%(a.ell,a.err),loc='right',size=11,color=col)
  ym=max(abs(v) for v in ax.get_ylim())
  ax.set_ylim(-ym,ym)
 axes[-1].set(xticks=np.arange(0,1.01,.125),xlabel='Radio orbital phase from the ascending node of the pulsar')
 finish(f,out/'orbital_wave.png')
def plot_checks(out,field,tests,ctr,ast,scan,geom):
 initialize()
 f=plt.figure(figsize=(11.7,8.45))
 f.subplots_adjust(left=.10,right=.965,top=.84,bottom=.085,hspace=.52,wspace=.41)
 f.text(.10,.949,'PSR J1957+2516   /   Localization and robustness',fontsize=18,weight='bold')
 f.text(.10,.909,'Gaia resolves the close pair. The two surveys use different time samples and photometric apertures.',color=sea,fontsize=11)
 ax=f.add_subplot(2,2,1)
 q=field[field.radius<4.2]
 ax.scatter(-q.east,q.north,s=60*10**(-.35*(q.g-20.)),color=blue,alpha=.65,edgecolors='white',linewidth=1.2)
 ax.scatter([0.],[0.],s=123,color=sea)
 ax.plot(0.,0.,'+',color='white',ms=9,mew=1.4)
 ax.annotate('Optical counterpart',(0.,0.),xytext=(-.2,1.10),ha='center',color=sea,weight='bold',arrowprops=dict(arrowstyle='-',color=sea,shrinkB=8))
 ax.annotate('Bright neighbor',(-geom['east']*-1,-geom['north']),xytext=(1.68,-2.),ha='center',color=blue,weight='bold',arrowprops=dict(arrowstyle='-',color=blue,shrinkB=11))
 ax.set(xlim=(-3.65,4.2),ylim=(-2.65,2.4),xlabel='West offset  (arcsec)',ylabel='North offset  (arcsec)',aspect='equal')
 ax.grid(color=pale,alpha=.6,zorder=0)
 ax.set_title('A    Gaia DR4 positions and G flux',loc='left',fontsize=11)
 ax=f.add_subplot(2,2,2)
 sel=['primary','without detrending','through eighth scan harmonic','nine CCD estimates','early','late','projected separation > 0.8 arcsec']
 labels=['Nominal','No scan terms','Extra terms','9 CCDs','Earlier','Later','Wide scans']
 a=tests[tests.source=='target'].set_index('test').loc[sel]
 ax.axvspan(ast.ell-ast.err,ast.ell+ast.err,color=sea,alpha=.10)
 ax.axvline(ast.ell,color=sea,alpha=.8)
 ax.set_yticks(range(7),labels[::-1])
 ax.errorbar(a.ell,np.arange(7)[::-1],xerr=a.err,color=ink,fmt='o',ms=5,capsize=3)
 ax.set(xlabel='In-phase semiamplitude  (ppt)',ylim=(-.6,6.6),xlim=(0,99))
 ax.grid(axis='y',color=pale,alpha=.5)
 ax.set_title('B    Gaia scan geometry and time splits',loc='left',fontsize=11)
 ax=f.add_subplot(2,2,3)
 ax.hist(ctr.sn,bins=32,color=ink)
 ax.axvline(ast.sn,color=sea,lw=2,ymax=.73)
 ax.text(.95,.88,'Measured %.2f'%ast.sn,weight='bold',color=sea,ha='right',transform=ax.transAxes)
 ax.set(xlabel='Cosine coefficient / day-clustered error',ylabel='Randomizations',xlim=(-5.7,10.25))
 ax.set_title('C    Orbit phase randomized by day',loc='left',fontsize=11)
 ax=f.add_subplot(2,2,4)
 ax.plot(scan.offset_s,scan.gaia,color=sea,lw=1.7,label='Gaia G')
 ax.plot(scan.offset_s,scan.ztf_sparse,color=orange,lw=1.7,label='ZTF sparse nights')
 ax.axvline(0.,color=ink,ls='--',lw=1)
 ax.set(xlabel='Trial period minus radio period  (s)',ylabel=r'Local $\Delta\chi^2$',xlim=(-.72,.72))
 ax.set_ylim(bottom=-3)
 ax.grid(axis='y',color=pale,alpha=.5)
 ax.legend(loc='upper left',fontsize=9)
 ax.set_title('D    Free phase and local period scan',loc='left',fontsize=11)
 finish(f,out/'diagnostics.png')

def main():
 P=Path(__file__).resolve().parent
 path=P/'input'
 expected=json.loads((path/'hashes.json').read_bytes())
 for k,h in expected.items():
  if hashlib.sha256((path/k).read_bytes()).hexdigest()!=h:raise ValueError('Input hash failed for '+k)
 out=P/'replay'
 out.mkdir(exist_ok=True)
 p=elements(path)
 data=tables(path,p)
 data['ztf']=pd.concat([data['zr'],data['zg']],ignore_index=True).sort_values('t').reset_index(drop=True)
 field,geom=relative(path,p)
 tests=diagnostics(data,p,geom)
 mainrows=tests[tests.test=='primary'].set_index('source')
 ast=mainrows.loc['target']
 z=mainrows.loc['ztf']
 geom['G_diluted_ppt']=ast.ell*geom['G_fraction']
 geom['G_diluted_err']=ast.err*geom['G_fraction']
 geom['needed_fraction']=z.ell/ast.ell
 geom['needed_fraction_err']=np.hypot(z.err/ast.ell,z.ell*ast.err/ast.ell**2)
 geom['actual_delta_G']=geom['mag_diff']
 dyn,orbit=physics(p,ast.ell)
 ctr,evidence=control(data['target'],p)
 d=data['ztf']
 sparse=d[d.groupby(np.floor(d.t)).expid.transform('size')<=5]
 scan=profile_clock(data['target'],p)
 scan=scan.rename(columns={'chi2':'gaia'})
 scan['ztf_sparse']=profile_clock(sparse,p).chi2.values
 scan['gaia']=scan.gaia-scan.gaia.min()
 scan['ztf_sparse']=scan.ztf_sparse-scan.ztf_sparse.min()
 curve=pd.concat([residual_table(data[name],p,name) for name in ('target','neighbor','ztf')],ignore_index=True)
 rows={}
 for lab,x in data.items():
  result,fit=estimate(x,p)
  rows[lab]=dict(**result,t0_mjd=x.t.min()+58999.5,t1_mjd=x.t.max()+58999.5,days_pre=np.floor(x.t).nunique(),days_retained=np.unique(np.floor(x.t.values[fit['ok']])).size,coefficients=fit['b'].tolist(),signal_covariance=fit['cov'][-4:,-4:].tolist())
 g=data['target']
 flags=dict(n_multi=int(g.multipeak.sum()),n_blend=int(g.blended.sum()))
 raw=pd.read_csv(path/'ztf.csv',dtype={'oid':str})
 counts={'initial':len(raw)}
 for key,mask in [('g_or_r',raw.filtercode.isin(['zg','zr'])),('clean',raw.catflags==0),('error',raw.magerr.between(.002,.08)),('chi',raw.chi<3.5),('sharp',raw.sharp.abs()<.8),('magnitude',raw.mag<19.7)]:
  raw=raw.loc[mask.loc[raw.index]]
  counts[key]=len(raw)
 counts.update(unique_exposures=raw.expid.nunique(),with_seeing=len(data['ztf']),clipped=rows['ztf']['used'])
 t=dict(ztf_accounting=counts,radio=p,geometry=geom,control=evidence,orbit=orbit,solutions=rows,flags=flags)
 for name,tab in dict(epochs=curve,sensitivity=tests,field=field,roche=dyn,clock=scan,null=ctr).items():
  tab.to_csv(out/(name+'.csv'),index=False,float_format='%.13g',lineterminator='\n')
 (out/'summary.json').write_bytes((json.dumps(t,indent=2,sort_keys=True,allow_nan=False,default=lambda y:y.item())+'\n').encode())
 plot_phase(out,data,curve,p,mainrows,geom)
 plot_checks(out,field,tests,ctr,ast,scan,geom)
 if not (ast.sn>5 and z.sn>3 and evidence['exceed']==0 and abs(evidence['recovered']-evidence['injected'])<3*evidence['err'] and abs(mainrows.loc['neighbor'].sn)<3):raise ValueError('Check failed')
 print('J1957+2516 | G=%.3f +/- %.3f ppt | ZTF blend=%.3f +/- %.3f ppt | null=%d/%d | injected=%.1f recovered=%.3f'%(ast.ell,ast.err,z.ell,z.err,evidence['exceed'],evidence['trials'],evidence['injected'],evidence['recovered']))
if __name__=='__main__':main()
