from pathlib import Path
import numpy as np
from qdk.simulation import NoiseConfig, run_qir
from qdk import qsharp, TargetProfile
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt

def generate_instructions(qirs): 
    txt = ""
    if any(code in name for code in ["_A", "_B", "_C2"] for name in qirs):
        Path("instructions/rep_instruction.qs").read_text()
    if any("_C2" in name for name in qirs):
        for name in qirs:
            if "_C2" in name:
                n = int(name.split("_")[0].replace("rep", ""))
                txt += "\n" + gen_decoder_C2(n) + gen_program_C2(n)
    
    return txt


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
    for i in 0..{n-1} {{
        for k in 0..32 {{
            H(data[i]); H(data[i]); 
        }}
    }}

    for i in 0..{n-2} {{
        CNOT(data[i], anc[i]);
        CNOT(data[i+1], anc[i]);
    }}
    let syndrome = MResetEachZ(anc);
    Decode{n}(data, syndrome);
    return (syndrome, MResetEachZ(data));
}}
"""


def generate_instructions(qirs): 
    txt = ""
    if any(code in name for code in ["_A", "_B", "_C2"] for name in qirs):
        Path("rep_instruction.qs").read_text()
    if any("_C2" in name for name in qirs):
        for name in qirs:
            if "_C2" in name:
                n = int(name.split("_")[0].replace("rep", ""))
                txt += "\n" + gen_decoder_C2(n) + gen_program_C2(n)
    
    return txt
    

def make_noise(p):
    noise = NoiseConfig()
    # Depolarizing on H, CZ and CX
    for gate in (noise.h, noise.cz, noise.cx):
        gate.set_depolarizing(p)
    # Bit flip on the qubit after measure/reset
    #noise.mresetz.x = p
    return noise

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
    return data

def plot_data(data, ps, ax):
    xs = np.logspace(np.log10(ps.min()), np.log10(ps.max()), 50)
    name = None
    for name, rows in data.items():
        ler = np.array([r[0] for r in rows]); err = np.array([r[1] for r in rows])
        ax.errorbar(ps, ler, yerr=err, marker="o", capsize=3, label=name.replace("()", ""))

    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Physical error rate p"); ax.set_ylabel("Logical error rate")
    #ax.set_title(name + " , bare-css/v1 protocol"); 
    ax.legend(); ax.grid(True, which="both", alpha=0.3)

def mainABC(qirs, shots, ps, ax, targetprofile):
    qsharp.init(target_profile=targetprofile)
    qsharp.eval(generate_instructions(qirs))

    data = simulate(qirs, ps, shots, targetprofile)
    #print(data)
    ## Plot results ##
    plot_data(data, ps, ax)



