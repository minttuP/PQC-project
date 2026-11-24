import numpy as np
from qdk.simulation import NoiseConfig, run_qir
from qdk import qsharp, TargetProfile
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt
from partsABC import mainABC, histogramsABC, get_timesABC, plot_times_ABC
from partD import mainD, plot_times_D1, plot_times_D2
from general import read_results, clean_results


ps = np.logspace(-5, -1, 11)
fig, ax = plt.subplots()
ax.plot(ps, ps, label="pL=p")

# Part A: simulate repetition codes with 3, 5 and 7 qubits with different error rates. Plot logical error rate. 
#mainABC(["rep3_A", "rep5_A", "rep7_A"], 10000000, ps[0:5], ax, TargetProfile.Adaptive_RI)

# Part B: Plot logical error rate, when lookup table is added for decoding
#mainABC(["rep3_B", "rep5_B", "rep7_B"], 100000, ps, ax, TargetProfile.Adaptive_RI)

# Part C: Plot logical error rate, when belief propagation error correction is added to QIR
#mainABC(["rep3_C2", "rep5_C2", "rep7_C2"],100000, ps, ax, TargetProfile.Adaptive_RI)

# Parts A-C: compare logical error rates between decoding methods
#fig1, ax1 = plt.subplots(1, 3)
#read_results(["rep3_A", "rep3_B", "rep3_C2"], ax1[0])

# Parts A-C: plot histograms of the measurement results
#fig2, ax2 = plt.subplots(1,3)
#histogramsABC(["rep3_A", "rep3_B", "rep3_C2"], 100000, [5e-3], ax2[0], TargetProfile.Adaptive_RI)
#histogramsABC(["rep5_A", "rep5_B", "rep5_C2"], 100000, [5e-3], ax2[1], TargetProfile.Adaptive_RI)
#histogramsABC(["rep7_A", "rep7_B", "rep7_C2"], 100000, [5e-3], ax2[2], TargetProfile.Adaptive_RI)

# Get time data
#blocks = [10, 20, 30, 40, 50, 60, 70, 80, 90, 100]
#codes_all = ["rep3_A", "rep3_B", "rep3_C2", "rep5_A", "rep5_B", "rep5_C2", "rep7_A", "rep7_B", "rep7_C2", "rep3_B_ref", "rep3_C2_ref", "rep5_B_ref", "rep5_C2_ref", "rep7_B_ref", "rep7_C2_ref"]
#codes_57 = ["rep5_A", "rep5_B", "rep5_C2", "rep7_A", "rep7_B", "rep7_C2", "rep5_B_ref", "rep5_C2_ref", "rep7_B_ref", "rep7_C2_ref"]
#codes_7 = ["rep7_A", "rep7_B", "rep7_C2", "rep7_B_ref", "rep7_C2_ref"]
#codes_5 = ["rep5_A", "rep5_B", "rep5_C2", "rep5_B_ref", "rep5_C2_ref"]
#for i in range(10):
#    get_timesABC(codes_7, blocks,  "X0X1X2X3X4X5X6")


#mainD(["steane_D1(1)"], 100, ps, ax, TargetProfile.Adaptive_RI)
#mainD(["steane_D1(2)"], 20, ps[0:7], ax, TargetProfile.Adaptive_RI)
#clean_results(["steane_D1(2)"])

#mainD(["steane_D2(1)"], 20, ps, ax, TargetProfile.Adaptive_RI)
#mainD(["steane_D2(2)"], 1, ps, ax, TargetProfile.Adaptive_RI)


#mainD(["steane_D2_ref(2)"], 1, ps, ax, TargetProfile.Adaptive_RI)
# TODO: obtain reference times: more iterations

#for i in range(20):
#    mainD(["steane_D2(2)"], 2, ps, ax, TargetProfile.Adaptive_RI)
#    mainD(["steane_D2(2)"], 3, ps, ax, TargetProfile.Adaptive_RI)
#    mainD(["steane_D2(2)"], 4, ps, ax, TargetProfile.Adaptive_RI)
#    mainD(["steane_D2(2)"], 5, ps, ax, TargetProfile.Adaptive_RI)

#for n in [110, 120, 130, 140, 150, 160, 170, 180, 190, 200]:
#    for i in range(20):
#        mainD(["steane_D2(1)"], n, ps, ax, TargetProfile.Adaptive_RI)


#plot_times_D2("steane_D2(1)", ax)
fig, ax1 = plt.subplots()
plot_times_ABC("rep3_A", ax1)
plot_times_ABC("rep3_B", ax1)
plot_times_ABC("rep3_C2", ax1)

fig, ax1 = plt.subplots()
plot_times_ABC("rep5_A", ax1)
plot_times_ABC("rep5_B", ax1)
plot_times_ABC("rep5_C2", ax1)

fig, ax1 = plt.subplots()
plot_times_ABC("rep7_A", ax1)
plot_times_ABC("rep7_B", ax1)
plot_times_ABC("rep7_C2", ax1)




plt.show()

# TODO: Collect data from ABC measurements with bitflips over half the bits
# TODO: D: add stim circuits and QIR logic documentation to the presentation
# TODO: collect decoding time per shot data from the QIR circuits at different noise levels and code distances (for all codes used before)
# TODO: latency analysis: time between last syndrome measurement vs correction ready.
# TODO: compare runtime and latency from different codes and error rates. 


# Save physical error rate, list of times, list of the correctness of the measurement result, explanation of measurement
# Fix the number or errors
# Explanation: How errors are injected?

# TODO: Data collection, rep time plotting function, D2 time plotting function