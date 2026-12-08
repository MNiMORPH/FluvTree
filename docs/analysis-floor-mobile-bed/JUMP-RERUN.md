STATUS: COMPLETE

# Jump rerun (held-jump against ChannelFilledError)

Branch analysis/jump-rerun. Hypothesis tested: the 1-m-bank jump now ends in ChannelFilledError.

## Command 1 (critical_runs.py; output critical_runs_jump_rerun_output.txt)

    OPTS=none,both BUDGET=120 NT=10 PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed timeout 3000 python -u docs/analysis-floor-mobile-bed/critical_runs.py held-jump held-jump-deep held-break

Pasted result (the note column is cut to 70 characters of the message by the script):

```
case         opt       dx ok        parts  fail  warn     wall   dz_head    dz_mid     vs_fv     vs_10  note
held-jump    none    1000   0/10        0    13     1      0.7    0.4996    0.9977       nan       nan  ChannelFilledError: a held channel (width="fixed") has filled with bed material at node 5 
held-jump    none     100   0/10        0    89     1     26.9    0.4052    2.2534       nan       nan  RuntimeError: the evolving-channel solver does not converge at any length of step do
held-jump    none      10   0/10        0    25     1      9.9    0.1892    0.9481       nan       nan  RuntimeError: the evolving-channel solver does not converge at any length of step do
held-jump    both    1000   0/10        0    11     0      1.9    0.3971    0.9974       nan       nan  ChannelFilledError: a held channel (width="fixed") has filled with bed material at node 5 
held-jump    both     100   0/10        0    47     0     55.4    0.4045    1.9270       nan       nan  ChannelFilledError: a held channel (width="fixed") has filled with bed material at node 51
held-jump    both      10   0/10        0     6     0    120.0    0.0000    0.0000       nan       nan  TimeoutError: over BUDGET inside a step
held-jump-deep none    1000   0/10        0    21     1      3.4   20.2667   14.9745       nan       nan  ChannelFilledError: a held channel (width="fixed") has filled with bed material at node 0 
held-jump-deep none     100   0/10        0   139     1     56.3    0.2738    3.3693       nan       nan  RuntimeError: the evolving-channel solver does not converge at any length of step do
held-jump-deep none      10   4/10      536   116     5    120.0   40.1961   55.7317   24.9142       nan  TimeoutError: over BUDGET inside a step
held-jump-deep both    1000   0/10        0    44     0     32.4   19.8033   26.5768       nan       nan  ChannelFilledError: a held channel (width="fixed") has filled with bed material at node 8 
held-jump-deep both     100   0/10        0    40     0    120.0    4.0482   16.7782       nan       nan  TimeoutError: over BUDGET inside a step
held-jump-deep both      10   0/10        0     4     0    120.0    0.0000    0.0000       nan       nan  TimeoutError: over BUDGET inside a step
held-break   none    1000  10/10       10     0    10      0.2  -28.5789  -44.8481    0.5225    3.0814  
held-break   none     100  10/10       10     0    10      0.2  -31.3546  -45.7723    0.5356    0.3057  
held-break   none      10  10/10       10     0    10      0.8  -31.6603  -45.8728    0.5380    0.0000  
held-break   both    1000  10/10       10     0     0      0.3  -28.3871  -44.7702    0.5144    3.2731  
held-break   both     100  10/10       10     0     0      0.7  -31.3508  -45.7706    0.5356    0.3094  
held-break   both      10  10/10       10     0     0     10.7  -31.6601  -45.8723    0.5380    0.0000
```

What it shows (measurement): no held-jump or held-jump-deep run finished a step, except held-jump-deep none dx=10 (4/10, then the 120 s limit). ChannelFilledError ended held-jump at dx=1000 (none and both) and dx=100 (both). RuntimeError (no convergence, supercritical flow in cells) ended held-jump at dx=100 and 10 (none) and held-jump-deep none dx=100. TimeoutError (120 s) ended held-jump both dx=10 and held-jump-deep both dx=10 and dx=100. held-break ran 10/10 in all six runs.

## Command 2 (jump_rerun_diag.py; output jump_rerun_diag_output.txt)

    PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/jump_rerun_diag.py

Each run under a 120 s alarm. The state printed is the solver's at the moment the exception was raised (inside the first step, steps done 0 unless stated), so the thalweg change is the change within that partial step.

```
=== held-jump opt=none dx=1000: steps done 0/10, wall 0.7 s
   exception class: ChannelFilledError
   message: a held channel (width="fixed") has filled with bed material at node 5 (segment 0, its node 5), 0.00351 yr into the step: its banks are lower than 0.1 mm, and its load there is 0 m3/s. This is a known limit of the held-width channel with one grain size, not a fault of the solve: where the bed is below its threshold of motion, or more load arrives than the channel carries, the channel fills, the flow leaves it for the floodplain, and it carries still less; bed load does not leave with the water, and a held channel can neither widen nor move. The state on the network is that of the moment it filled. What changes it: a discharge, width or slope at which the bed moves along the whole river (Shields number above critical); a smaller supply; or the width on its law (width="dynamic").
   least bank height: node 5, x - 5000 m = +0.0 m, bank 3.6906e-06 m, depth h 0.286616 m, thalweg change +0.997676 m
=== held-jump opt=none dx=100: steps done 0/10, wall 28.1 s
   exception class: RuntimeError
   message: the evolving-channel solver does not converge at any length of step down to 1.13 s, and the flow is supercritical in 52 cells (first: 0). The energy equation is solved from downstream, for subcritical flow.
   least bank height: node 50, x - 5000 m = +0.0 m, bank 0.0125361 m, depth h 0.232296 m, thalweg change +2.25336 m
=== held-jump opt=none dx=10: steps done 0/10, wall 13.4 s
   exception class: RuntimeError
   message: the evolving-channel solver does not converge at any length of step down to 1.16 s, and the flow is supercritical in 503 cells (first: 0). The energy equation is solved from downstream, for subcritical flow.
   least bank height: node 499, x - 5000 m = -10.0 m, bank 0.101367 m, depth h 0.275361 m, thalweg change +0.926754 m
=== held-jump opt=both dx=1000: steps done 0/10, wall 2.1 s
   exception class: ChannelFilledError
   message: a held channel (width="fixed") has filled with bed material at node 5 (segment 0, its node 5), 0.00654 yr into the step: its banks are lower than 0.1 mm, and its load there is 0 m3/s. This is a known limit of the held-width channel with one grain size, not a fault of the solve: where the bed is below its threshold of motion, or more load arrives than the channel carries, the channel fills, the flow leaves it for the floodplain, and it carries still less; bed load does not leave with the water, and a held channel can neither widen nor move. The state on the network is that of the moment it filled. What changes it: a discharge, width or slope at which the bed moves along the whole river (Shields number above critical); a smaller supply; or the width on its law (width="dynamic").
   least bank height: node 5, x - 5000 m = +0.0 m, bank 2.63455e-06 m, depth h 0.296271 m, thalweg change +0.997442 m
=== held-jump opt=both dx=100: steps done 0/10, wall 49.8 s
   exception class: ChannelFilledError
   message: a held channel (width="fixed") has filled with bed material at node 51 (segment 0, its node 51), 0.0106 yr into the step: its banks are lower than 0.1 mm, and its load there is 0 m3/s. This is a known limit of the held-width channel with one grain size, not a fault of the solve: where the bed is below its threshold of motion, or more load arrives than the channel carries, the channel fills, the flow leaves it for the floodplain, and it carries still less; bed load does not leave with the water, and a held channel can neither widen nor move. The state on the network is that of the moment it filled. What changes it: a discharge, width or slope at which the bed moves along the whole river (Shields number above critical); a smaller supply; or the width on its law (width="dynamic").
   least bank height: node 51, x - 5000 m = +100.0 m, bank 1.1437e-05 m, depth h 0.258437 m, thalweg change +0.987828 m
=== held-jump opt=both dx=10: steps done 0/10, wall 120.0 s
   exception class: TimeoutError
   message: 120 s alarm
   least bank height: node 0, x - 5000 m = -5000.0 m, bank 1 m, depth h 0.392243 m, thalweg change +0 m
=== held-jump-deep opt=none dx=1000: steps done 0/10, wall 3.5 s
   exception class: ChannelFilledError
   message: a held channel (width="fixed") has filled with bed material at node 0 (segment 0, its node 0), 0.00687 yr into the step: its banks are lower than 0.1 mm, and its load there is 0 m3/s. This is a known limit of the held-width channel with one grain size, not a fault of the solve: where the bed is below its threshold of motion, or more load arrives than the channel carries, the channel fills, the flow leaves it for the floodplain, and it carries still less; bed load does not leave with the water, and a held channel can neither widen nor move. The state on the network is that of the moment it filled. What changes it: a discharge, width or slope at which the bed moves along the whole river (Shields number above critical); a smaller supply; or the width on its law (width="dynamic").
   least bank height: node 0, x - 5000 m = -5000.0 m, bank 3.2775e-06 m, depth h 0.449428 m, thalweg change +20.2667 m
   thalweg change at the 12 nodes around the break (x-5000 [m]: dz [m]):
   -5000: +20.267  -4000: +18.832  -3000: +14.504  -2000: +22.519  -1000: +18.091  +0: +14.974  +1000: +17.449  +2000: +5.0885  +3000: +10.675  +4000: +6.1083
   sign of successive differences: --+--+-+-
=== held-jump-deep opt=none dx=100: steps done 0/10, wall 55.2 s
   exception class: RuntimeError
   message: the evolving-channel solver does not converge at any length of step down to 1.88 s, and the flow is supercritical in 25 cells (first: 3). The energy equation is solved from downstream, for subcritical flow.
   least bank height: node 45, x - 5000 m = -500.0 m, bank 19.8703 m, depth h 0.269342 m, thalweg change +5.68912 m
   thalweg change at the 12 nodes around the break (x-5000 [m]: dz [m]):
   -600: +1.4911  -500: +5.6891  -400: +3.2502  -300: +2.3838  -200: +4.4038  -100: +3.7924  +0: +3.3693  +100: +1.1269  +200: +0.082926  +300: +0.047944  +400: +0.052719  +500: +0.053121
   sign of successive differences: +--+-----++
=== held-jump-deep opt=none dx=10: steps done 4/10, wall 120.0 s
   exception class: TimeoutError
   message: 120 s alarm
   least bank height: node 995, x - 5000 m = +4950.0 m, bank 0.000111737 m, depth h 0.253637 m, thalweg change +25.1255 m
   thalweg change at the 12 nodes around the break (x-5000 [m]: dz [m]):
   -60: +56.687  -50: +56.751  -40: +56.817  -30: +56.882  -20: +56.947  -10: +57.013  +0: +57.078  +10: +56.989  +20: +56.9  +30: +56.811  +40: +56.722  +50: +56.634
   sign of successive differences: ++++++-----
=== held-jump-deep opt=both dx=1000: steps done 0/10, wall 19.7 s
   exception class: ChannelFilledError
   message: a held channel (width="fixed") has filled with bed material at node 8 (segment 0, its node 8), 0.295 yr into the step: its banks are lower than 0.1 mm, and its load there is 0 m3/s. This is a known limit of the held-width channel with one grain size, not a fault of the solve: where the bed is below its threshold of motion, or more load arrives than the channel carries, the channel fills, the flow leaves it for the floodplain, and it carries still less; bed load does not leave with the water, and a held channel can neither widen nor move. The state on the network is that of the moment it filled. What changes it: a discharge, width or slope at which the bed moves along the whole river (Shields number above critical); a smaller supply; or the width on its law (width="dynamic").
   least bank height: node 8, x - 5000 m = +3000.0 m, bank 1.91813e-05 m, depth h 0.293759 m, thalweg change +16.2627 m
   thalweg change at the 12 nodes around the break (x-5000 [m]: dz [m]):
   -5000: +19.803  -4000: +19.988  -3000: +20.242  -2000: +21.099  -1000: +23  +0: +26.577  +1000: +18.497  +2000: +23.33  +3000: +16.263  +4000: +15.099
   sign of successive differences: +++++-+--
=== held-jump-deep opt=both dx=100: steps done 0/10, wall 66.3 s
   exception class: ChannelFilledError
   message: a held channel (width="fixed") has filled with bed material at node 33 (segment 0, its node 33), 0.00296 yr into the step: its banks are lower than 0.1 mm, and its load there is 0 m3/s. This is a known limit of the held-width channel with one grain size, not a fault of the solve: where the bed is below its threshold of motion, or more load arrives than the channel carries, the channel fills, the flow leaves it for the floodplain, and it carries still less; bed load does not leave with the water, and a held channel can neither widen nor move. The state on the network is that of the moment it filled. What changes it: a discharge, width or slope at which the bed moves along the whole river (Shields number above critical); a smaller supply; or the width on its law (width="dynamic").
   least bank height: node 33, x - 5000 m = -1700.0 m, bank 2.16942e-06 m, depth h 2.28874 m, thalweg change +17.0994 m
   thalweg change at the 12 nodes around the break (x-5000 [m]: dz [m]):
   -600: +7.7072  -500: +14.683  -400: +16.741  -300: +18.089  -200: +19.236  -100: +19.19  +0: +18.349  +100: +16.18  +200: +11.116  +300: +6.0079  +400: +14.486  +500: +8.584
   sign of successive differences: ++++-----+-
=== held-jump-deep opt=both dx=10: steps done 0/10, wall 120.0 s
   exception class: TimeoutError
   message: 120 s alarm
   least bank height: node 0, x - 5000 m = -5000.0 m, bank 30 m, depth h 0.392243 m, thalweg change +0 m
   thalweg change at the 12 nodes around the break (x-5000 [m]: dz [m]):
   -60: +0  -50: +0  -40: +0  -30: +0  -20: +0  -10: +0  +0: +0  +10: +0  +20: +0  +30: +0  +40: +0  +50: +0
   sign of successive differences: -----------
```

What it shows (measurement): the ChannelFilledError message states the node, the time into the step (0.00351 yr to 0.295 yr) and banks below 0.1 mm. For held-jump (1-m banks) the least-bank node is at the break (x = 5000 m) at dx=1000 (bank 3.6906e-06 m, thalweg +0.997676 m) and 100 m below the break at dx=100 with both options (bank 1.1437e-05 m). In the RuntimeError runs the least-bank node is also at or within 10 m of the break (x-5000 = +0.0 and -10.0 m) with banks of 0.0125 and 0.101 m, so those runs stopped with the bank nearly but not fully filled. For held-jump-deep dx=1000 the thalweg changes of the 12 nodes around the break alternate in sign of difference ("--+--+-+-" and "+++++-+--"), values between +5 and +22 m; at dx=100 (both) the sign string is "++++-----+-", and in the 4/10-step dx=10 (none) run the nodes within 60 m of the break are smooth (+56.687 to +57.078 m, differences of 0.06 to 0.09 m).

## Interpretation (marked as such)

The 1-m-bank jump failure at 1000 m cells (both options) and 100 m cells (both) is consistent with the known filling-channel limit. At dx=100 and 10 without options, and at dx=10 with options, it is not shown to be that limit: the first two ended in non-convergence with supercritical cells (banks not yet filled), the last by the time limit. The deep-bank case does not reproduce a clean node-to-node sawtooth at dx=10; at dx=1000 the bed is irregular from node to node, but those nodes are 1 km apart and also filled (bank 3e-06 m, 1.9e-05 m) before stopping.
