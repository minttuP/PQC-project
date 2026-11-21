import numpy as np
from qdk.simulation import NoiseConfig, run_qir
from qdk import qsharp, TargetProfile
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt
from partsABC import mainABC
from partD import mainD


ps = np.logspace(-5, -1, 11)
fig, ax = plt.subplots()
ax.plot(ps, ps, label="pL=p")

# Part A: plot different repetition codes
#mainABC(["rep3_A", "rep5_A", "rep7_A"], 10000, ps, ax, TargetProfile.Adaptive_RI, "rep_instruction.qs")

#mainABC(["rep3_B", "rep5_B", "rep7_B"], 10000, ps, ax, TargetProfile.Adaptive_RI, "rep_instruction.qs")

#mainABC(["rep3_A", "rep3_B", "rep3_C"], 10000, ps, ax, TargetProfile.Adaptive_RI, "rep_instruction.qs")
#mainABC(["rep5_A", "rep5_B", "rep5_C"], 10000, ps, ax, TargetProfile.Adaptive_RI, "rep_instruction.qs")
#mainABC(["rep7_A", "rep7_B", "rep7_C"], 10000, ps, ax, TargetProfile.Adaptive_RI, "rep_instruction.qs")

#mainABC(["rep3_C1", "rep5_C1", "rep7_C1"], 10000, ps, ax, TargetProfile.Unrestricted, "rep_instruction.qs")

#mainABC(["rep3_C2", "rep5_C2", "rep7_C2"], 10000, ps, ax, TargetProfile.Adaptive_RI)

#mainD(["steane_D1(2)"], 30, ps, ax, TargetProfile.Adaptive_RI)

mainD(["steane_D1(1)"], 30, ps, ax, TargetProfile.Adaptive_RI)
mainD(["steane_D1(1)"], 30, ps, ax, TargetProfile.Adaptive_RI)

plt.show()