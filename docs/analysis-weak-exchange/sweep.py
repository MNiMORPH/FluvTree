import trace as t
for f in (2.0, 5.0, 0.5, 0.2):
    for Xi in (0.3, 0.1, 0.03, 0.01, 0.003, 0.001):
        t.run(Xi, f, 250, nsteps=8, budget=40)
