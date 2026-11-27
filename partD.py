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
import time, json
from partsABC import make_noise, plot_data, save_data

# ---- must match ConcatenatedSteane.qs ---------------------------------------
PERM = [1, 2, 0, 3, 4, 5, 6]                       # outer qubit j -> sub-block
STEANE_ROWS = [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]]

def plot_times_D1(name, ax, settings=["everything"]): 
    """
    Settings: what things to plot
    - everything: plot everything available for the dataset
    - all: both failed and correct
    - fail: times for only failed shots
    - correct: times for only correct shots
    """
    with open("times/" + name + ".json", "r") as f:
        data = json.load(f)
    keys = data.keys()

    failed_times = []; failed_ps = []
    correct_times = []; correct_ps = []
    all_times = []; ps = []

    for error_rate in keys: 
        # Calculate the average time it took to decode failed shots, correct shots and all shots for this error rate. 
        fail_sum = 0; fail_count = 0
        correct_sum = 0; correct_count = 0
        for failed, time in data[error_rate]:
            time = time *1e-6
            if failed: 
                fail_sum += time
                fail_count += 1
            else: 
                correct_sum += time
                correct_count += 1

        # Log obtained times
        if fail_count: failed_times.append(fail_sum / fail_count); failed_ps.append(float(error_rate))
        if correct_count: correct_times.append(correct_sum / correct_count); correct_ps.append(float(error_rate))
        all_times.append((fail_sum + correct_sum) / len(data[error_rate]))
        ps.append(float(error_rate))

    # Plot obtained times
    if "all" in settings or "everything" in settings: 
        ax.plot(ps, all_times, label=name + ": all")
    if "fail" in settings or "everything" in settings: 
        ax.plot(failed_ps, failed_times, label=name + ": failed")
    if "correct" in settings or "everything" in settings: 
        ax.plot(correct_ps, correct_times, label=name + ": correct")

    ax.set_ylabel("time (ms)")
    ax.set_xlabel("physical error rate")
    ax.set_xscale("log")
    ax.legend()

def group(data): 
    # Group data by the number of shots
    fail_counts = dict()
    times = dict()
    for fails, time, shots in data: 
        fail_counts[shots] = fail_counts.get(shots, []) + [fails]
        times[shots] = times.get(shots, []) + [time]

    return fail_counts, times

def fit_lines(grouped_data, settings): 
    result = dict()
    for error_rate, value in grouped_data.items():
        times = value[1]

        SHOTS = list(times.keys())
        avg_times = np.asarray([sum(timelist) / len(timelist) for key, timelist in times.items()])

        print(SHOTS)
        print(avg_times)
        intercept, slope = np.polynomial.polynomial.polyfit(SHOTS, avg_times, 1)
        if "slopes" in settings:
            fig, ax = plt.subplots()
            ax.plot(SHOTS, avg_times, 'x')
            ax.plot(SHOTS, np.array(SHOTS)*slope + intercept , '--')
            ax.set_title(str(error_rate))

        result[error_rate] = [slope, intercept]


    # return dictionary of slopes and intercepts: 
    return result


def plot_times_D2(name, ax, settings=["everything"]): 
    """
    settings: 
    - slopes: plot shots, time graph for all error rates. 
    """
    # data[error_rate][i] contains (fail_count, time, shots) from one run_qir call
    with open("times/" + name + ".json", "r") as f:
        data = json.load(f)
    
    ref_file_name = name.split("(")[0] + "_ref(" + name.split("(")[1]
    with open("times/"+ ref_file_name + ".json", "r") as f: 
        ref_data = json.load(f)

    # Group results by the number of shots
    grouped = {key: group(value) for key, value in data.items()} # {error_rate: ({shots: fails}, {shots: times})}
    grouped_ref = {key: group(value) for key, value in ref_data.items()}
    # Calculate slope and intercept for all error rates
    # slope = time / shot, intercept = initialization time
    fitted_results = fit_lines(grouped, settings) # {error_rate: [slope, intercept]}
    fitted_results_ref = fit_lines(grouped_ref, settings)

    # Calculate time for decoding
    time_per_shot = []
    time_per_decoding = []
    time_per_ref_shot = []
    ps = []
    for key, value in fitted_results.items():
        if fitted_results_ref.get(key, None):
            time_per_shot.append((value[0])*1e-6)
            time_per_decoding.append((value[0] - fitted_results_ref[key][0]) *1e-6)
            time_per_ref_shot.append(fitted_results_ref[key][0]*1e-6)
            ps.append(float(key))
    ax.plot(ps, time_per_shot, label = name + ": shot")
    ax.plot(ps, time_per_decoding, label = name + ": decoding")
    ax.set_xlabel("physical error rate")
    ax.set_xscale("log")
    ax.set_ylabel("time (ms)")
    ax.legend()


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

    fails = []
    times = []

    for shot in shots: 
        bits = np.array([int(r == qsharp.Result.One) for r in shot], dtype=np.uint8)

        syndrome = (H @ bits) % 2                    # classical syndrome
        t0 = time.perf_counter_ns()
        correction = decoder.decode(syndrome)        # BP-OSD
        times.append(time.perf_counter_ns() - t0)
        corrected = bits ^ correction
        # Logical operator = all-ones; initial logical state has parity 0.
        fails.append(int(corrected.sum() % 2))
    
    return fails, times

def save_D1_times(name, error_rate, fail_array, times):
    with open("times/" + name + ".json", "r") as f:
        prev_dict = json.load(f)

    # Update results: 
    err_results = prev_dict.get(str(error_rate), [])

    for i in range(len(fail_array)): 
        # Saves 1 for fails if the shot failed, zero if it succeeded
        err_results.append([fail_array[i], times[i]])
    
    prev_dict[str(error_rate)] = err_results

    with open("times/" + name + ".json", "w") as f:
        f.write(json.dumps(prev_dict, indent=4))

def save_D2_times(name, ps, data, times):
    with open("times/" + name + ".json", "r") as f:
        prev_dict = json.load(f)

    for i in range(len(ps)): 
        # saves [fails, time, shots]
        prev_dict[str(ps[i])] = prev_dict.get(str(ps[i]), []) + [[int(data[i][0]*data[i][2]), times[i], data[i][2]]]

    with open("times/" + name + ".json", "w") as f:
        f.write(json.dumps(prev_dict, indent=4))



def logical_error_rateD(name: str, shots, error_rate: float, H):
    if "_D1" in name: 
        fail_array, times = decode_D1(name, shots, error_rate, H)
        fails = sum(fail_array)

        save_D1_times(name, error_rate, fail_array, times)

    elif "_D2" in name:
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
        times = []
        for p in ps:
            print("running QIR")
            t0 = time.perf_counter_ns()
            shots = qsharp.run(name, shots=SHOTS, noise=make_noise(p), type="clifford")
            times.append(time.perf_counter_ns() - t0)
            #print(Counter(str(r) for r in shots))
            data[name].append(logical_error_rateD(name, shots, p, H)) 
        if "_D2" in name: 
            save_D2_times(name, ps, data[name], times)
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
