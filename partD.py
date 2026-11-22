"""
Decode the concatenated Steane code (Q# circuit) with BP-OSD, outside of QIR.

    pip install qsharp ldpc numpy scipy

The Q# program produces raw measurement bits of a noisy logical memory
experiment. Syndromes and decoding are computed here, classically.
"""
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from qdk import qsharp
from ldpc import BpOsdDecoder          # ldpc >= 2.0
import numpy as np
from qdk.simulation import NoiseConfig, run_qir
from qdk import qsharp, TargetProfile
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt
from partsABC import make_noise, plot_data, save_data

# ---- must match ConcatenatedSteane.qs ---------------------------------------
PERM = [1, 2, 0, 3, 4, 5, 6]                       # outer qubit j -> sub-block
STEANE_ROWS = [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]]


def check_supports(level: int):
    """Stabilizer supports (same pattern for X and Z) of the level-`level` code."""
    if level == 0:
        return []
    m = 7 ** (level - 1)
    checks = []
    # Inner stabilizers: a copy of the level-1 code inside every sub-block.
    sub = check_supports(level - 1)
    for i in range(7):
        checks += [[i * m + q for q in s] for s in sub]
    # Outer stabilizers: logical operator (all ones) of the sub-blocks involved.
    for row in STEANE_ROWS:
        support = []
        for j in row:
            b = PERM[j]
            support += list(range(b * m, (b + 1) * m))
        checks.append(sorted(support))
    return checks


def check_matrix(level: int) -> sp.csr_matrix:
    n = 7 ** level
    supports = check_supports(level)
    H = np.zeros((len(supports), n), dtype=np.uint8)
    for r, s in enumerate(supports):
        H[r, s] = 1
    return sp.csr_matrix(H)

def decode_D1(name, shots, error_rate, H): 
    level = int("".join([ele for ele in name if ele.isdigit()])[1])
    num_qubits = 7 ** level

    decoder = BpOsdDecoder(
        H,
        error_rate=float(error_rate),
        max_iter=max(num_qubits, 20),
        bp_method="product_sum",
        osd_method="osd_cs",
        osd_order=min(7, num_qubits),
    )

    fails = 0

    for shot in shots: 
        bits = np.array([int(r == qsharp.Result.One) for r in shot], dtype=np.uint8)

        syndrome = (H @ bits) % 2                    # classical syndrome
        correction = decoder.decode(syndrome)        # BP-OSD
        corrected = bits ^ correction
        # Logical operator = all-ones; initial logical state has parity 0.
        fails += int(corrected.sum() % 2)
    
    return fails


def logical_error_rateD(name: str, shots, error_rate: float, H):
    if "_D1" in name: 
        fails = decode_D1(name, shots, error_rate, H)
    elif "_D2" in name:
        print(shots)
        fails = sum([s == qsharp.Result.One for s in shots])
        print(fails)

    num_shots = len(shots)
    p = fails / num_shots
    print("fails: ", fails, ", shots: ", len(shots))

    # Save results to fold
    errors = np.sqrt(max(p * (1 - p), 1e-12) / num_shots)
    return p, errors, num_shots


def simulateD(qirs, ps, SHOTS):
    data = {name: [] for name in qirs}
    for name in qirs:
        print(name)
        if "_D1" in name: 
            level = int("".join([ele for ele in name if ele.isdigit()])[1])
            H = check_matrix(level)
            # Sanity check: Z-type and X-type checks are identical, so they must commute.
            assert not ((H @ H.T).toarray() % 2).any()
            print("H formed")
        else: 
            H = None

        for p in ps:
            shots = qsharp.run(name, shots=SHOTS, noise=make_noise(p))
            #print(Counter(str(r) for r in shots))
            data[name].append(logical_error_rateD(name, shots, p, H)) 
        save_data(name, ps, data[name])
    return data




def mainD(qirs, shots, ps, ax, targetprofile):
    qsharp.init(target_profile=targetprofile)
    qsharp.eval((Path(__file__).parent / "concatenated_steane.qs").read_text())
    print("Circuit compiled")
    data = simulateD(qirs, ps, shots)
    #print(data)
    ## Plot results ##
    plot_data(data, ps, ax)
