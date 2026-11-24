from pathlib import Path
import numpy as np
from qdk.simulation import run_qir
from qdk import qsharp, TargetProfile
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt
from general import make_noise, plot_data, save_data


def gen_decoder_C2(n, iters=None, L=1):
    iters = iters or n
    out = [f"operation Decode{n}(data : Qubit[], syndrome: Result[]) : Unit {{"]
    for c in range(n - 1):
        out.append(f"    let s{c} = syndrome[{c}] == One ? -1 | 1;")
    adj = {v: [c for c in (v - 1, v) if 0 <= c < n - 1] for v in range(n)}
    v2c = {(c, v, 0): str(L) for c in range(n - 1) for v in (c, c + 1)}
    for t in range(1, iters + 1):
        c2v = {}
        for c in range(n - 1):
            for v, other in ((c, c + 1), (c + 1, c)):
                name = f"m{t}_{c}_{v}"
                out.append(f"    let {name} = s{c} * {v2c[(c, other, t-1)]};")
                c2v[(c, v)] = name
        for c in range(n - 1):
            for v in (c, c + 1):
                terms = [c2v[(c2, v)] for c2 in adj[v] if c2 != c]
                name = f"u{t}_{c}_{v}"
                out.append(f"    let {name} = {L}" + "".join(f" + {x}" for x in terms) + ";")
                v2c[(c, v, t)] = name
    for v in range(n):
        out.append(f"    let post{v} = {L}" + "".join(f" + {c2v[(c, v)]}" for c in adj[v]) + ";")
        out.append(f"    if post{v} < 0 {{ X(data[{v}]); }}")
    out.append("}")
    return "\n".join(out)

def gen_program_C2(n):
    return f"""
operation rep{n}_C2() : (Result[], Result[]) {{
    use data = Qubit[{n}];
    use anc = Qubit[{n-1}];
    for i in 1..{n-1} {{ CNOT(data[0], data[i]); }}

    // Add noise
    addNoise(data, {n}, 32);

    for i in 0..{n-2} {{
        CNOT(data[i], anc[i]);
        CNOT(data[i+1], anc[i]);
    }}
    let syndrome = MResetEachZ(anc);
    Decode{n}(data, syndrome);
    return (syndrome, MResetEachZ(data));
}}

operation rep{n}_C2_ref() : (Result[], Result[]) {{
    use data = Qubit[{n}];
    use anc = Qubit[{n-1}];
    for i in 1..{n-1} {{ CNOT(data[0], data[i]); }}

    // Add noise
    addNoise(data, {n}, 32);

    for i in 0..{n-2} {{
        CNOT(data[i], anc[i]);
        CNOT(data[i+1], anc[i]);
    }}
    let syndrome = MResetEachZ(anc);
    return (syndrome, MResetEachZ(data));
}}
"""


def generate_instructions(qirs): 
    txt = ""
    if any(code in name for code in ["_A", "_B", "_C2"] for name in qirs):
        txt += Path("rep_instruction.qs").read_text()
    if any("_C2" in name for name in qirs):
        for name in qirs:
            if "_C2" in name:
                n = int(name.split("_")[0].replace("rep", ""))
                txt += "\n" + gen_decoder_C2(n) + gen_program_C2(n)
    
    return txt
    


def meas_to_string(meas):
    s = ""
    for r in meas:
        if  r == qsharp.Result.One:
            s += "1"
        else:
            s += "0"
    return s

decoders = {
    "5_1_3": [
        ["00000", "10010", "01001", "11011", "10100", "00110", "11101", "01111", "01010", "11000", "00011", "10001", "11110", "01100", "10111", "00101"], 
        ["11111", "01101", "10110", "00100", "01011", "11001", "00010", "10000", "10101", "00111", "11100", "01110", "00001", "10011", "01000", "11010"]
    ],
    "steane": [
        ["0000000", "1010101", "0110011", "1100110", "0001111", "1011010", "0111100", "1101001"], 
        ["1111111", "0101010", "1001100", "0011001", "1110000", "0100101", "1000011", "0010110"]
    ]
}
def get_fails(name, shots): 
    if "rep" in name: 
        fails = 0
        for s in shots:
            result = sum([ r == qsharp.Result.One for r in s[1]])
            if result > len(s[1]) / 2 :
                fails += 1
        return fails
    else: 
        zeros = decoders[name.replace("_B()", "").replace("_A()", "")][0]
        return sum([meas_to_string(s[1]) not in zeros for s in shots])

def logical_error_rate(name, shots):
    if not shots:
        return np.nan, np.nan, 0

    # Count failures in the codewords
    fails = get_fails(name, shots)

    n = len(shots)
    p = fails / n
    print("fails: ", fails, ", shots: ", len(shots))

    errors = np.sqrt(max(p * (1 - p), 1e-12) / n)
    return p, errors, n

def simulate(qirs, ps, SHOTS, targetprofile):
    data = {name: [] for name in qirs}
    for name in qirs:
        if targetprofile == TargetProfile.Adaptive_RI: 
            qir = qsharp.compile(name + "()")
            for p in ps:
                shots = run_qir(qir, shots=SHOTS, noise=make_noise(p), type="clifford")
                #print(Counter(str(r) for r in shots))
                data[name].append(logical_error_rate(name, shots))
        elif targetprofile == TargetProfile.Unrestricted: 
            for p in ps:
                shots = qsharp.run(name + "(" + str(p) + ")", shots=SHOTS, noise=make_noise(p))
                #print(Counter(str(r) for r in shots))
                data[name].append(logical_error_rate(name, shots))
        else: 
            raise ValueError('No match for profile')
        save_data(name, ps, data[name])
    return data

def mainABC(qirs, shots, ps, ax, targetprofile):
    qsharp.init(target_profile=targetprofile)
    qsharp.eval(generate_instructions(qirs))

    data = simulate(qirs, ps, shots, targetprofile)
    #print(data)
    ## Plot results ##
    plot_data(data, ps, ax)



def histogramsABC(qirs, SHOTS, ps, ax, targetprofile):
    qsharp.init(target_profile=targetprofile)
    qsharp.eval(generate_instructions(qirs))
    results = []
    legends = []
    bin_count = 0
    
    for name in qirs: 
        print(name)
        for p in ps:
            qir = qsharp.compile(name + "()")
            shots = run_qir(qir, shots=SHOTS, noise=make_noise(p), type="clifford")
            bin_count = max(bin_count, len(shots[0][1])+1)
            data = [sum([r == qsharp.Result.One for r in s[1]]) for s in shots]

            #counts = np.bincount(data, minlength=bin_count)
            #ax.bar(range(bin_count), counts)
            results.append(data)
            label = ""
            if len(qirs)>1: label += name
            if len(ps)>1: label += f", {p:.3e}"
            legends.append(label)


    #ax.set_xticks(range(bin_count))
    bins = np.arange(-0.5, bin_count+0.5, 1)
    ax.hist(results, bins)
    ax.set_xticks(range(bin_count))
    ax.set_xlabel("Number of flipped data qubits")
    ax.set_ylabel("Count")
    ax.legend(legends)

import time
import json

def save_times(name, results, definition): 
    with open("times/" + name + ".json", "r") as f:
        prev_dict = json.load(f)

    # Update results: 
    prev_dict[definition] = prev_dict.get(definition, []) + results

    with open("times/" + name + ".json", "w") as f:
        f.write(json.dumps(prev_dict, indent=4))


def get_timesABC(qirs, blocks, definition, ps = [0]):
    
    qsharp.init(target_profile=TargetProfile.Adaptive_RI)
    qsharp.eval(generate_instructions(qirs))

    for name in qirs: 
        print(name)
        qir = qsharp.compile(name + "()")

        results = [] # [(p, fails, shots, t)]
        # Time corresponds to one run_qir call. (nanoseconds?)
        for p in ps: 
            for shots_per_block in blocks:
                # Get time for the shots
                t0 = time.perf_counter_ns()
                shots = run_qir(qir, shots=shots_per_block, noise=make_noise(p), type="clifford")
                t = time.perf_counter_ns() - t0
                fails = get_fails(name, shots)
                results.append((p, fails, shots_per_block, t))
        save_times(name, results, definition)


def group(data): 
    # {N_bit_errors: {shots: times}}
    # Group data by the number of shots
    result = dict()
    for key, value in data.items():
        times = result.get(key.count('X'), dict())
        for p, fails, shots, time in value: 
            times[shots] = times.get(shots, []) + [time]

        result[key.count('X')] = times

    return result

def fit_lines(grouped_data, settings): 
    result = dict()
    for key, times in grouped_data.items():
        SHOTS = list(times.keys())
        avg_times = np.asarray([sum(timelist) / len(timelist) for key, timelist in times.items()])

        intercept, slope = np.polynomial.polynomial.polyfit(SHOTS, avg_times, 1)
        if "slopes" in settings:
            fig, ax = plt.subplots()
            ax.plot(SHOTS, avg_times, 'x')
            ax.plot(SHOTS, np.array(SHOTS)*slope + intercept , '--')

        result[key] = [slope, intercept]


    # return dictionary of slopes and intercepts: 
    return result


def plot_times_ABC(name, ax, settings=["everything"]): 
    """
    settings: 
    - slopes: plot shots, time graph for all error rates. 
    """
    # data[error_rate][i] contains (fail_count, time, shots) from one run_qir call
    with open("times/" + name + ".json", "r") as f:
        data = json.load(f)

    try: 
        with open("times/"+ name+ "_ref.json", "r") as f: 
            ref_data = json.load(f)
    except:
        ref_data = {}

    # Group results by the number of shots
    grouped = group(data) # {N_bit_errors: {shots: times}}
    grouped_ref = group(ref_data)
    # Calculate slope and intercept for all datasets
    # slope = time / shot, intercept = initialization time
    fitted_results = fit_lines(grouped, settings) # {key: [slope, intercept]}
    fitted_results_ref = fit_lines(grouped_ref, settings)

    # Calculate time for decoding
    time_per_shot = []
    time_per_decoding = []
    time_per_ref_shot = []
    labels_ref = []
    labels = []
    for key, value in fitted_results.items():
        time_per_shot.append((value[0])*1e-9)
        labels.append(key)
        if fitted_results_ref.get(key, None):
            time_per_decoding.append((value[0] - fitted_results_ref[key][0]) *1e-9)
            time_per_ref_shot.append(fitted_results_ref[key][0]*1e-9)
            labels_ref.append(key)
    ax.plot(labels, time_per_shot, label = name + ": shot")
    ax.plot(labels_ref, time_per_decoding, label = name + ": decoding")
    ax.set_xlabel("Number of bit flip errors")
    ax.set_ylabel("time (s)")
    ax.legend()