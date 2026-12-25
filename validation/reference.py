from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.bloch import P, apply_rf
from src.pulses import sinc_pulse,g90
from src.sequence import equilibrium,excite,spin_echo,load_g_opt
OUT=ROOT/'results'/'validation'/'python'
OUT.mkdir(parents=True,exist_ok=True)
def save(name,z,M):
    np.savez(OUT/(name+'.npz'),z=z,M=M,Mx=M[0],My=M[1],Mz=M[2],Mxy=np.hypot(M[0],M[1]))
    print(name, 'saved',len(z),'spins')
for n in (2,3,4):
    z=np.arange(-400,401)*0.00005
    M=equilibrium(len(z),P); g=load_g_opt(n,P)
    save(f'V1_n{n}',z,excite(M,z,n,0,P))
    save(f'V2_n{n}',z,apply_rf(M,z,sinc_pulse(n,P['tau'],P['dt']),180,0,g*g90(P),0,P))
    echo,_=spin_echo(M,z,n,0,g,P,K=1)
    save(f'V3_n{n}',z,echo)
    z=np.arange(-600,601)*0.00005; M=equilibrium(len(z),P)
    _,before=spin_echo(M,z,n,.003,g,P,K=1)
    save(f'V4_before_n{n}',z,before)
    echo,_=spin_echo(before,z,n,-.003,g,P,K=1)
    save(f'V4_n{n}',z,echo)
z=np.arange(-400,401)*.00005+.020
save('V0_n3',z,excite(equilibrium(len(z),P),z,3,.020,P))
