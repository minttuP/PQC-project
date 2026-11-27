import numpy as np
from qdk.simulation import NoiseConfig, run_qir
from qdk import qsharp, TargetProfile
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt
from partsABC import mainABC, histogramsABC, get_timesABC, plot_times_ABC_ungrouped
from partD import mainD, plot_times_D1, plot_times_D2
from general import read_results, clean_results


ps = np.logspace(-5, -1, 11)
fig, ax = plt.subplots()
ax.plot(ps, ps, label="pL=p")

# Part A: simulate repetition codes with 3, 5 and 7 qubits with different error rates. Plot logical error rate. 
#mainABC(["rep3_A", "rep5_A", "rep7_A"], 100000, ps, ax, TargetProfile.Adaptive_RI)

# Part B: Plot logical error rate, when lookup table is added for decoding
#mainABC(["rep3_B", "rep5_B", "rep7_B"], 100000, ps, ax, TargetProfile.Adaptive_RI)

# Part C: Plot logical error rate, when belief propagation error correction is added to QIR
#mainABC(["rep3_C2", "rep5_C2", "rep7_C2"],100000, ps, ax, TargetProfile.Adaptive_RI)

# Collect data for different numbers of error correcting rounds
#mainABC(["rep7_B_0rounds", "rep7_B_1rounds", "rep7_B_2rounds", "rep7_B_3rounds"],100000, ps, ax, TargetProfile.Adaptive_RI)
#mainABC(["rep7_C2_0rounds", "rep7_C2_1rounds", "rep7_C2_2rounds", "rep7_C2_3rounds"],100000, ps, ax, TargetProfile.Adaptive_RI)

# Parts A-C: compare logical error rates between number of repetitions
#fig1, ax1 = plt.subplots(1, 3)
#ax1[0].plot(ps, ps, label="pL=p")
#ax1[1].plot(ps, ps, label="pL=p")
#ax1[2].plot(ps, ps, label="pL=p")
#read_results(["rep3_A", "rep5_A", "rep7_A"], ax1[0])
#read_results(["rep3_B", "rep5_B", "rep7_B"], ax1[1])
#read_results(["rep3_C2", "rep5_C2", "rep7_C2"], ax1[2])
#ax1[0].set_title("No decoding")
#ax1[1].set_title("Lookup table")
#ax1[2].set_title("Belief propagation")

#Parts A-C: compare logical error rates between different methods
#fig1, ax1 = plt.subplots(1, 3)
#ax1[0].plot(ps, ps, label="pL=p")
#ax1[1].plot(ps, ps, label="pL=p")
#ax1[2].plot(ps, ps, label="pL=p")
#read_results(["rep3_A", "rep3_B", "rep3_C2"], ax1[0])
#read_results(["rep5_A", "rep5_B", "rep5_C2"], ax1[1])
#read_results(["rep7_A", "rep7_B", "rep7_C2"], ax1[2])
#ax1[0].set_title("Distance 3")
#ax1[1].set_title("Distance 5")
#ax1[2].set_title("Distance 7")

# Parts A-C: compare logical error rates between number of rounds
#fig2, ax2 = plt.subplots(1,2)
#ax2[0].plot(ps, ps, label="pL=p")
#ax2[1].plot(ps, ps, label="pL=p")
#read_results(["rep7_B_0rounds", "rep7_B_1rounds",  "rep7_B_2rounds", "rep7_B_3rounds"], ax2[0])
#read_results(["rep7_C2_0rounds", "rep7_C2_1rounds",  "rep7_C2_2rounds", "rep7_C2_3rounds"], ax2[1])
#ax2[0].set_title("Lookup table")
#ax2[1].set_title("Belief propagation")

# Parts A-C: running times
#time_results = dict()
#fig_all, ax_all = plt.subplots()
#fig_sub, ax_sub = plt.subplots()
#for name, color, shape in [("rep3_A", "tab:blue", 'x'), ("rep3_B", "tab:orange", 'x'), ("rep3_C2", "tab:green", 'x')]+[("rep5_A", "tab:blue", 'o'), ("rep5_B", "tab:orange", 'o'), ("rep5_C2", "tab:green", 'o')]+ [("rep7_A", "tab:blue", 's'), ("rep7_B", "tab:orange", 's'), ("rep7_C2", "tab:green", 's')] : 
#    print(name)
#    if "_B" in name or "_C2" in name:
#        result = plot_times_ABC_ungrouped(name, color, shape, ax_all = ax_all, ax_sub = ax_sub)
#    else:
#        result = plot_times_ABC_ungrouped(name, color, shape, ax_all = ax_all)
#    fits = {"intercept_all": result[0][0], "slope_all": result[0][1]}
#    if len(result)>1: 
#        fits["intercept_sub"] = result[1][0]
#        fits["slope_sub"]= result[1][1]
#    time_results[name] = fits

#print(time_results)
#fig, ax = plt.subplots(1, 2)
#ax[0].set_title("Running times")
#ax[0].plot([3,5,7], [time_results["rep3_B"]["slope_all"], time_results["rep5_B"]["slope_all"], time_results["rep7_B"]["slope_all"]], label = "Lookup table")
#ax[0].plot([3,5,7], [time_results["rep3_C2"]["slope_all"], time_results["rep5_C2"]["slope_all"], time_results["rep7_C2"]["slope_all"]], label = "Belief propagation")
#ax[0].plot([3,5,7], [time_results["rep3_A"]["slope_all"], time_results["rep5_A"]["slope_all"], time_results["rep7_A"]["slope_all"]], label = "No decoding")
#ax[0].set_xlabel("Number of qubits")
#ax[0].set_ylabel("Running time (s)")
#ax[0].legend()

#ax[1].set_title("Decoding times")
#ax[1].plot([3,5,7], [time_results["rep3_B"]["slope_sub"], time_results["rep5_B"]["slope_sub"], time_results["rep7_B"]["slope_sub"]], label = "Lookup table")
#ax[1].plot([3,5,7], [time_results["rep3_C2"]["slope_sub"], time_results["rep5_C2"]["slope_sub"], time_results["rep7_C2"]["slope_sub"]], label = "Belief propagation")
#ax[1].set_xlabel("Number of qubits")
#ax[1].set_ylabel("Decoding time (s)")

# Parts A-C: plot histograms of the measurement results
#fig2, ax2 = plt.subplots(1,3)
#histogramsABC(["rep3_A", "rep3_B", "rep3_C2"], 100000, [5e-3], ax2[0], TargetProfile.Adaptive_RI)
#histogramsABC(["rep5_A", "rep5_B", "rep5_C2"], 100000, [5e-3], ax2[1], TargetProfile.Adaptive_RI)
#histogramsABC(["rep7_A", "rep7_B", "rep7_C2"], 100000, [5e-3], ax2[2], TargetProfile.Adaptive_RI)

# Get time data from repetition codes
#blocks = [110, 120, 130, 140, 150, 160, 170, 180, 190, 200]
#codes_all = ["rep3_A", "rep3_B", "rep3_C2", "rep5_A", "rep5_B", "rep5_C2", "rep7_A", "rep7_B", "rep7_C2", "rep3_B_ref", "rep3_C2_ref", "rep5_B_ref", "rep5_C2_ref", "rep7_B_ref", "rep7_C2_ref"]
#get_timesABC(codes_all, blocks,  "None")


# D: Get data from BP-OSD decoding
#mainD(["steane_D1(2)", "steane_D1(2)"], 100000, ax, TargetProfile.Adaptive_RI)

# Get data from in QIR decoding
#mainD(["steane_D2(1)", "steane_D2(2)"], 20, ps, ax, TargetProfile.Adaptive_RI)

# Collect reference times
#mainD(["steane_D2_ref(1)", "steane_D2_ref(2)"], 20, ps, ax, TargetProfile.Adaptive_RI)

# Collect data for steane_D2
#mainD(["steane_D2(1)", "steane_D2(2)"], 10000, ps, ax,  TargetProfile.Adaptive_RI)

# Plot error rates for steane codes
#fig, ax = plt.subplots()
#read_results(["steane_D1(1)", "steane_D1(2)", "steane_D2(1)", "steane_D2(2)"], ax)
#ax.legend(["BP-OSD, 1 layer", "BP-OSD, 2 layers", "QIR decoding, 1 layer", "QIR decoding 2 layers"])

# Plot time data from D2 codes
#fig, ax = plt.subplots(1,2)
#plot_times_D2("steane_D2(1)", ax[0])
#plot_times_D2("steane_D2(2)", ax[1])
#ax[0].set_title("1 layer"); ax[1].set_title("2 layers")
#ax[0].legend(("Running", "Decoding"))
#ax[1].legend(["Running", "Decoding"])

#fig, ax = plt.subplots(1,2)
#plot_times_D1("steane_D1(1)", ax[0])
#plot_times_D1("steane_D1(2)", ax[1])

plt.show()