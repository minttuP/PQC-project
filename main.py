import numpy as np
from qdk.simulation import NoiseConfig, run_qir
from qdk import qsharp, TargetProfile
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt
from partsABC import mainABC, histogramsABC
from partD import mainD
from general import read_results, clean_results


ps = np.logspace(-5, -1, 11)
fig, ax = plt.subplots()
ax.plot(ps, ps, label="pL=p")

# Part A: simulate repetition codes with 3, 5 and 7 qubits with different error rates. Plot logical error rate. 
#mainABC(["rep3_A", "rep5_A", "rep7_A"], 10000000, ps[0:5], ax, TargetProfile.Adaptive_RI)

# Part B: Plot logical error rate, when lookup table is added for decoding
# TODO: Collect data
#mainABC(["rep3_B", "rep5_B", "rep7_B"], 10000000, ps[0:5], ax, TargetProfile.Adaptive_RI)

# Part C: Plot logical error rate, when belief propagation error correction is added to QIR
# TODO: Collect data
#mainABC(["rep3_C2", "rep5_C2", "rep7_C2"], 10000000, ps[0:5], ax, TargetProfile.Adaptive_RI)

# Parts A-C: compare logical error rates between decoding methods
#fig1, ax1 = plt.subplots(1, 3)
#read_results(["rep3_A", "rep3_B", "rep3_C2"], ax1[0])

# Parts A-C: plot histograms of the measurement results
fig2, ax2 = plt.subplots(1,3)
histogramsABC(["rep3_A", "rep3_B", "rep3_C2"], 100000, [5e-3], ax2[0], TargetProfile.Adaptive_RI)
histogramsABC(["rep5_A", "rep5_B", "rep5_C2"], 100000, [5e-3], ax2[1], TargetProfile.Adaptive_RI)
histogramsABC(["rep7_A", "rep7_B", "rep7_C2"], 100000, [5e-3], ax2[2], TargetProfile.Adaptive_RI)

#mainD(["steane_D1(1)"], 10, ps, ax, TargetProfile.Adaptive_RI)
#mainD(["steane_D1(2)"], 5, ps, ax, TargetProfile.Adaptive_RI)

#mainD(["steane_D2(2)"], 20, ps, ax, TargetProfile.Adaptive_RI)
#mainD([], 10, ps, ax, TargetProfile.Adaptive_RI)

plt.show()
# TODO: test new steane_D1, test steane_D2
# TODO: add majority voting to QIR, not python