"""The gravel river of the tests with its channel filled: the discharge as a sheet
over the whole valley width (wide flow, R = h, the closure's own resistance and
transport law). At what slope does the sheet reach the threshold of motion, and at
what slope does it carry the supply?
Run: PYTHONPATH=../../src python sheet_threshold.py"""
import sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, '../analysis-stage2-benchmark')
from rivers import RIVERS, load
print(__doc__)
r=RIVERS["gravel"]; c=r["c"]; Q,B,S0=r["Q"],r["B"],r["S0"]
K=c._resistance_coefficient()
print("gravel river: Q %g m3/s, valley %g m, slope %g, D %g m, threshold Shields stress %g"%(Q,B,S0,c.D,c.tau_star_c))
def sheet(S):
    h=(Q/(B*K*S**0.5))**0.6
    return h, h*S/(c.R*c.D)
for S in (S0, 2*S0, 3*S0):
    h,t=sheet(S); print("sheet over the whole valley at slope %.4f: depth %.3f m, Shields stress %.4f = %.3f of threshold, load %.4g m3/s"%(S,h,t,t/c.tau_star_c,B*c._unit_sediment_discharge(h,S)))
Sc=brentq(lambda S: sheet(S)[1]-c.tau_star_c,1e-4,0.1)
print("slope at which that sheet reaches the threshold: %.5f = %.2f x the starting slope"%(Sc,Sc/S0))
Qs=load(r,1.0)
for f in (1,2):
    Sx=brentq(lambda S: B*c._unit_sediment_discharge(sheet(S)[0],S)-f*Qs,Sc,0.5)
    print("slope at which the sheet carries %d x the starting load (%.4g m3/s): %.5f = %.2f x the starting slope"%(f,f*Qs,Sx,Sx/S0))
b=float(c.channel_width(Q,S0)); h=float(c.flow_depth_fixed_width(Q,S0,b))
print("the self-formed channel at the starting slope: width %.1f m, depth %.3f m, Shields stress %.4f = %.3f of threshold"%(b,h,h*S0/(c.R*c.D),h*S0/(c.R*c.D)/c.tau_star_c))
