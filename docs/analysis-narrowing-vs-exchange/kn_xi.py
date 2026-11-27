# Relation (DESIGN-channel-width-dynamics.md Sect. 7): zeta_dot/N_b = (4 Xi/k_n)(q_s/Dq_s)(H/h)
# Setting zeta_dot = N_b/c (c=1: all narrowing on one bank; c=2: N_b shared by two banks), h=H:
#   Xi_equiv = k_n * r / (4 c),  r = Dq_s/q_s = 1 - (1+eps)^(-p), eps=0.2
eps=0.2
print("r = Dq_s/q_s: gravel near threshold (bank below threshold) r=1")
for p in (1.5,2.5): print(f"  sand, q_s ~ tau^{p}: r = {1-(1+eps)**(-p):.3f}")
cases=[("Green R. (sand, constrained)",0.121,[1-(1.2)**-1.5,1-(1.2)**-2.5]),
       ("Diamond Fork (gravel, weak)",3.99e-3,[1.0]),
       ("OTTAR gravel low",3e-4,[1.0]),("OTTAR gravel high",5e-3,[1.0])]
print("\nXi equivalent to OTTAR k_n:   case, k_n, r, Xi(c=1), Xi(c=2)")
for n,k,rs in cases:
    for r in rs: print(f"  {n:30s} {k:9.3g} {r:6.3f} {k*r/4:9.3g} {k*r/8:9.3g}")
print("\nk_n equivalent to field Xi (c=1 / c=2):")
for n,X,r in [("Fraser gravel",0.15,1.0),("Tanana low",0.0344,1.0),("Tanana high",0.061,1.0),
              ("Powder (p=2.5)",0.00835,1-(1.2)**-2.5),("Chippewa (p=2.5)",0.00404,1-(1.2)**-2.5),("Jamuna (p=2.5)",0.0982,1-(1.2)**-2.5)]:
    print(f"  {n:20s} Xi={X:8.3g}  k_n = {4*X/r:8.3g} / {8*X/r:8.3g}")
