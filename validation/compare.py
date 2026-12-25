"""Compare measured simulator outputs; never manufacture missing results."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]/'results'/'validation'
(ROOT/'figures').mkdir(exist_ok=True)
def edges(z,y):
    h=y.max()/2; ix=np.flatnonzero(y>=h)
    if not len(ix) or ix[0]==0 or ix[-1]==len(y)-1: return np.nan,np.nan
    i,j=ix[0],ix[-1]
    return np.interp(h,y[i-1:i+1],z[i-1:i+1]),np.interp(h,y[j:j+2][::-1],z[j:j+2][::-1])
rows=[]
for path in sorted((ROOT/'python').glob('V*.npz')):
    name=path.stem; k=ROOT/'koma'/f'{name}.csv'
    row=dict(case=name,status='MISSING')
    if not k.exists(): rows.append(row); continue
    p=np.load(path); z=p['z']; a=p['M']; data=np.loadtxt(k,delimiter=',',skiprows=1)
    if data.shape!=(len(z),4) or not np.allclose(data[:,0],z,atol=1e-12,rtol=0): raise ValueError(f'{name}: mismatched grid')
    b=data[:,1:].T
    if not np.isfinite(b).all(): raise ValueError(f'{name}: nonfinite values')
    u=np.hypot(a[0],a[1]); v=np.hypot(b[0],b[1]); dz=np.abs(a[2]-b[2]); dxy=np.abs(u-v)
    center=.020 if name.startswith('V0') else -.003 if name.startswith('V4') else 0.
    mask=np.abs(z-center)<=.0025+1e-12
    sa=abs(np.sum(a[0,mask]+1j*a[1,mask])); sb=abs(np.sum(b[0,mask]+1j*b[1,mask])); ratio=sb/sa if sa>1e-12 else np.nan
    l,r=edges(z,u); L,R=edges(z,v); fw=abs((R-L)-(r-l))*1000; ce=abs((L+R)/2-.020)*1000
    longitudinal=name.startswith(('V2','V4_before'))
    err=float(dz.max() if longitudinal else dxy.max())
    if name.startswith('V0'): passed=ce<=.1
    elif name.startswith('V1'): passed=max(err,dz.max())<.01 and fw<=.05
    elif longitudinal: passed=err<.01
    else: passed=err<.01 and abs(ratio-1)<=.01
    row.update(status='PASS' if passed else 'FAIL',max_profile_error=err,max_Mz_error=float(dz.max()),max_Mxy_error=float(dxy.max()),fwhm_difference_mm=fw if not longitudinal else '',signal_ratio=ratio if name.startswith(('V3','V4_n')) else '',center_error_mm=ce if name.startswith('V0') else '')
    rows.append(row)
    np.savez(ROOT/'koma'/f'{name}.npz',z=z,M=b,Mx=b[0],My=b[1],Mz=b[2],Mxy=v)
    fig,ax=plt.subplots(2,1,sharex=True,figsize=(8,6),gridspec_kw={'height_ratios':[2,1]})
    for label,aa,bb in ([('Mz',a[2],b[2])] if longitudinal else [('Mxy magnitude',u,v)]+([('Mz',a[2],b[2])] if name.startswith('V1') else [])):
        line=ax[0].plot(z*1000,aa,label='Python '+label)[0]; ax[0].plot(z*1000,bb,'--',color=line.get_color(),label='KomaMRI '+label); ax[1].plot(z*1000,np.abs(aa-bb),label=label)
    ax[0].legend(); ax[0].set_ylabel('Normalized magnetization'); ax[0].set_title(name+' — '+row['status']); ax[1].axhline(.01,ls=':',color='gray'); ax[1].set_ylabel('Absolute error'); ax[1].set_xlabel('z (mm)'); ax[1].legend(); fig.tight_layout(); fig.savefig(ROOT/'figures'/f'{name}.png',dpi=180); plt.close(fig)
    print(name,row['status'],'profile error',err,'signal ratio',ratio)
fields=['case','status','max_profile_error','max_Mz_error','max_Mxy_error','fwhm_difference_mm','signal_ratio','center_error_mm']
with (ROOT/'summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)
print('Summary:', {s:sum(r['status']==s for r in rows) for s in ('PASS','FAIL','MISSING')})
