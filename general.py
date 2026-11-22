from qdk.simulation import NoiseConfig, run_qir
import numpy as np

def make_noise(p):
    noise = NoiseConfig()
    # Depolarizing on H, CZ and CX
    for gate in (noise.h, noise.cz, noise.cx):
        gate.set_depolarizing(p)
    # Bit flip on the qubit after measure/reset
    #noise.mresetz.x = p
    return noise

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

def save_data(name, ps, data):
    with open("results/" + name, "a") as f:
        for i in range(len(ps)):
            error_rate = ps[i]
            p, errors, num_shots = data[i]
            fails = int(p*num_shots)
            f.write(str(error_rate) + ";" + str(fails) + ";" + str(num_shots) + "\n")

def clean_results(qirs):
    for qir in qirs: 
        fails = dict()
        totals = dict()
        with open("results/" + qir) as f: 
            for line in f.readlines():
                splitted = line.split(";")
                error_rate = splitted[0]; fail = int(splitted[1]); total = int(splitted[2])
                fails[error_rate] = fails.get(error_rate, 0) + int(fail)
                totals[error_rate] = totals.get(error_rate, 0) + int(total)

        with open("results/" + qir, "w") as f:
            for key in fails.keys(): 
                line = key + ";" + str(fails[key]) + ";" + str(totals[key]) + "\n"
                f.write(line)

        
def read_results(qirs, ax): 
    for qir in qirs: 
        fails = dict()
        totals = dict()
        with open("results/" + qir) as f: 
            for line in f.readlines():
                splitted = line.split(";")
                error_rate = splitted[0]; fail = int(splitted[1]); total = int(splitted[2])
                fails[error_rate] = fails.get(error_rate, 0) + int(fail)
                totals[error_rate] = totals.get(error_rate, 0) + int(total)
        print(fails.values(), totals.values())
        data = []
        errors = fails.keys()
        for key in errors: 

            num_shots = totals[key]
            p = fails[key] / num_shots
            print(key, "fails: ", fails[key], ", shots: ", num_shots)

            # Save results to fold
            error_bars = np.sqrt(max(p * (1 - p), 1e-12) / num_shots)

            data.append((p, error_bars, num_shots)) 

        # Plot data
        ps = np.array([float(er) for er in errors])
        xs = np.logspace(np.log10(ps.min()), np.log10(ps.max()), 50)

        ler = np.array([r[0] for r in data]); err = np.array([r[1] for r in data])
        ax.errorbar(ps, ler, yerr=err, marker="o", capsize=3, label=qir)

        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("Physical error rate p"); ax.set_ylabel("Logical error rate")
        #ax.set_title(name + " , bare-css/v1 protocol"); 
        ax.legend(); ax.grid(True, which="both", alpha=0.3)