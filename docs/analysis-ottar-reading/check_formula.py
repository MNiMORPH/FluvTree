"""Check of my analytic e-folding formulas against numerical derivatives of OTTAR's widen()."""
import sys, warnings; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg')
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0,'/home/awickert/models/OTTAR'); import ottar
YR=365.25*86400
def W(rw,b,Q):
    rw.bi=b; rw.hclass.set_b(b); rw.dt=1.; h=rw.hclass.depth_from_discharge(Q)
    rw.tau_bank=rw.rho*rw.g*h*rw.S/(1+rw.Parker_epsilon); rw.h=h; rw.compute__u_star__tau__K_Ey(); rw.widen(); return rw.db_widening
# cohesive only (parameters of manuscript Fig. 8a / examples/shear_stress_tests_1fig.py L23-26), Q chosen by me = 5 m3/s
rw=ottar.RiverWidth(h_banks=1.2,S=1E-3,tau_crit=2.,k_d=1E-6,k_E=0.,f_stickiness=0.,k_n_noncohesive=0.,b0=20.,D=None)
rw.initialize_flow_calculations(0.03,100,1.5,use_Rh=True)
Q=5.
bthr=brentq(lambda b: W(rw,b,Q)-1e-30,0.05,1e4,xtol=1e-10)
b=bthr*(1-1e-6); d=1e-5*b
Tnum=-1/((W(rw,b,Q)-W(rw,b-d,Q))/d)
h=rw.hclass.depth_from_discharge(Q); m=0.6*(1+2*h/b)+2*h/b
Tan=b*rw.h_banks/(2*m*rw.k_d*h*rw.tau_crit)
print(f'cohesive: Q={Q}, b_thr={bthr:.4f} m, h={h:.4f} m, m=-dlnh/dlnb={m:.4f}; T_w numerical={Tnum/YR:.5g} yr; analytic b*h_banks/(2 m k_d h tau_c)={Tan/YR:.5g} yr; wide-channel 5 b h_banks/(6 k_d h tau_c)={5*b*rw.h_banks/(6*rw.k_d*h*rw.tau_crit)/YR:.5g} yr')
# noncohesive only: schematic gravel values but tau_crit None so only the noncohesive law acts; Q=12
rw=ottar.RiverWidth(h_banks=1.,S=1E-2,tau_crit=None,k_d=None,k_E=8E-3,f_stickiness=0.,k_n_noncohesive=0.,b0=4.,D=0.06)
rw.initialize_flow_calculations(0.025,100,1.75,use_Rh=True)
Q=12.
bthr=brentq(lambda b: W(rw,b,Q)-1e-30,0.05,1e4,xtol=1e-10)
b=bthr*(1-1e-6); d=1e-5*b
Tnum=-1/((W(rw,b,Q)-W(rw,b-d,Q))/d)
h=rw.hclass.depth_from_discharge(Q); m=0.6*(1+2*h/b)+2*h/b
R=1.65; tf=10.6*(rw.D/R*rw.g)**.5; C=2*3.6*rw.k_E*rw.D/(tf*(1-rw.porosity))
Tan=b*rw.h_banks/(m*C*h*rw.tau_star_crit_sed)
print(f'noncohesive (code form): Q={Q}, b_thr={bthr:.4f} m, h={h:.4f} m, m={m:.4f}; T_w numerical={Tnum/YR:.5g} yr = {Tnum/86400:.4g} d; analytic b*h_banks/(m C h tau*_c)={Tan/YR:.5g} yr, C=7.2 k_E D/(t_flight (1-lambda))={C:.4g} m/s')
print(f'  same with manuscript Eq 11-12 (no porosity, Delta t_m=10.6 sqrt(D/(R g))): {Tan/YR/(rw.g*(1-rw.porosity)):.5g} yr')
print('bed-load narrowing cutoff: (1+eps)^(5/3) =', 1.2**(5/3.))
