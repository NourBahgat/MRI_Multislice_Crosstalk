"""Export the existing Python RF samples to Pulseq, with finite gradient ramps."""
from pathlib import Path
import sys, csv, argparse
import numpy as np
import pypulseq as pp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.bloch import P
from src.pulses import sinc_pulse,g90,GBAR
from src.sequence import load_g_opt
OUT=ROOT/'results'/'validation'
parser=argparse.ArgumentParser()
parser.add_argument('--offset-sign',type=int,choices=[-1,1],default=1)
args=parser.parse_args()
# Idealized high slew for numerical validation, not a clinical scanner prescription.
R=10e-6
system=pp.Opts(max_grad=60,grad_unit='mT/m',max_slew=1000,slew_unit='T/m/s',gamma=GBAR,rf_raster_time=1e-6,grad_raster_time=R,block_duration_raster=R,rf_dead_time=0,rf_ringdown_time=0)
(OUT/'sequences').mkdir(parents=True,exist_ok=True)
rows=[]
for name in ['V0_n3']+[f'{v}_n{n}' for v in ('V1','V2','V3','V4_before','V4') for n in (2,3,4)]:
    n=int(name[-1]); tp=2*n*P['tau']; G=g90(P)*GBAR; g=load_g_opt(n,P)
    seq=pp.Sequence(system); clock=0.
    def add(*events):
        global clock
        seq.add_block(*events); clock+=pp.calc_duration(*events)
    def until(t):
        d=round((t-clock)/R)*R
        if d < -1e-9: raise RuntimeError(f'{name}: overlapping events at {clock} > {t}')
        if d>0: add(pp.make_delay(d))
    def pulse(flip,phase,grad,zk):
        _,a=sinc_pulse(n,P['tau'],P['dt'])
        samples=np.repeat(a,round(P['dt']/system.rf_raster_time))
        freq=args.offset_sign*grad*zk
        rf=pp.make_arbitrary_rf(samples,flip_angle=np.deg2rad(flip),dwell=system.rf_raster_time,delay=R,freq_offset=freq,phase_offset=np.deg2rad(phase)-2*np.pi*freq*tp/2,system=system,use='excitation' if flip==90 else 'refocusing')
        gz=pp.make_trapezoid('z',amplitude=grad,flat_time=tp,rise_time=R,fall_time=R,system=system)
        add(rf,gz)
    def excite(zk):
        pulse(90,90,G,zk)
        add(pp.make_trapezoid('z',area=-G*(tp/2+R),system=system))
    def echo(start,zk):
        until(start); excite(zk)
        until(start+P['TE']/2); pulse(180,0,g*G,zk)
        until(start+R+tp/2+P['TE'])
    if name.startswith('V0'): excite(.020)
    elif name.startswith('V1'): excite(0)
    elif name.startswith('V2'): pulse(180,0,g*G,0)
    elif name.startswith('V3'): echo(0,0)
    else:
        echo(0,.003); until(P['TRmin'])
        if not name.startswith('V4_before'): echo(P['TRmin'],-.003)
    ok,errors=seq.check_timing()
    if not ok: raise RuntimeError(f'{name}: {errors}')
    seq.write(str(OUT/'sequences'/f'{name}.seq'))
    ref=np.load(OUT/'python'/f'{name}.npz'); z=ref['z']
    np.savetxt(OUT/'sequences'/f'{name}_z.csv',z,fmt='%.17g')
    rows.append([name,n,clock,args.offset_sign,g])
    print(name,'timing OK',round(clock*1000,4),'ms')
with (OUT/'sequences'/'manifest.csv').open('w',newline='') as f:
    w=csv.writer(f); w.writerow(['case','n','duration_s','offset_sign','g']); w.writerows(rows)
