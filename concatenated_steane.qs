import Std.Diagnostics.Fact;
import Std.Measurement.MResetEachZ;

// -----------------------------------------------------------------------------
// Concatenated Steane [[7,1,3]] code
//
// Register layout (level L, n = 7^L qubits, m = 7^(L-1)):
//   * The register is split into 7 contiguous sub-blocks of m qubits.
//   * Sub-block i holds outer-code qubit j where PERM[j] = i, i.e.
//     outer-code qubit j lives in sub-block PERM[j].
//   * The first qubit of every (sub-)block is its "input" qubit, so the
//     logical input of the whole construction is qs[0].
//   * Every sub-block is itself a level L-1 concatenated Steane block.
//
// Steane stabilizers (both X and Z type), in code-qubit indices:
//   {0,2,4,6}, {1,2,5,6}, {3,4,5,6}
// Logical X = X on all qubits, logical Z = Z on all qubits.
// -----------------------------------------------------------------------------

/// Maps outer code qubit j (0..6) to the sub-block that holds it.
/// Code qubit 2 is the encoder's input, so it is placed in sub-block 0
/// (which starts at qs[0]).

operation addNoise(data: Qubit[], n: Int, k: Int) : Unit {
    // Adding random errors: error happens with gates with some propability. 
    // Simulates waiting time
    for i in 0..n-1 {
        for k in 0..k {
            H(data[i]); H(data[i]); 
        }
    }
}

function SteanePerm() : Int[] {
    [1, 2, 0, 3, 4, 5, 6]
}

/// One Steane encoding step acting on the first qubits of the 7 sub-blocks.
/// `qs` has length 7*m, the sub-blocks are qs[i*m .. (i+1)*m-1] and `m` is the stride.
/// The state to be encoded must sit on qs[0] (= code qubit 2); the other six
/// qubits at stride positions must be in |0>.
operation EncodeSteaneStrided(qs : Qubit[], m : Int) : Unit {
    let perm = SteanePerm();
    let q = j -> qs[perm[j] * m];

    // Spread the logical X representative X2 X4 X5 (weight 3).
    CNOT(q(2), q(4));
    CNOT(q(2), q(5));

    // Create the superposition over the X stabilizer group.
    // Pivot qubits 0, 1, 3 each appear in exactly one X stabilizer.
    H(q(0));
    H(q(1));
    H(q(3));

    CNOT(q(0), q(2)); CNOT(q(0), q(4)); CNOT(q(0), q(6));   // {0,2,4,6}
    CNOT(q(1), q(2)); CNOT(q(1), q(5)); CNOT(q(1), q(6));   // {1,2,5,6}
    CNOT(q(3), q(4)); CNOT(q(3), q(5)); CNOT(q(3), q(6));   // {3,4,5,6}
}

/// Encodes the state of qs[0] into a `level`-fold concatenated Steane code.
/// All other qubits must be in |0>. Requires Length(qs) == 7^level.
/// level = 0 is the identity (bare physical qubit).
operation EncodeConcatenatedSteane(qs : Qubit[], level : Int) : Unit {
    Fact(level >= 0, "level must be non-negative.");
    Fact(Length(qs) == 7^level, "Register must contain exactly 7^level qubits.");

    if level > 0 {
        let m = 7^(level - 1);
        // Outer code first ...
        EncodeSteaneStrided(qs, m);
        // ... then encode every outer qubit with a level-1 lower code.
        for i in 0..6 {
            EncodeConcatenatedSteane(qs[i * m..(i + 1) * m - 1], level - 1);
        }
    }
}

/// Code-capacity memory experiment.
///  * Prepares logical |0> (xBasis = false) or logical |+> (xBasis = true).
///  * Encodes with `level` concatenation levels.
///  * Applies the given X and Z Pauli errors (one flag per physical qubit).
///  * Measures every physical qubit in the Z basis (or X basis if xBasis).
/// The raw bits are returned; syndrome extraction and decoding happen in
/// classical post-processing (BP-OSD in Python), not inside QIR.
operation steane_D1(level : Int) : Result[] {
    let n = 7^level;
    use qs = Qubit[n];

    EncodeConcatenatedSteane(qs, level);

    // Inject errors
    addNoise(qs, n, 32);

    return MResetEachZ(qs);
}

operation steaneD1_1(): Result[] {steane_D1(1)}
operation steaneD1_2(): Result[] {steane_D1(2)}

import Std.Convert.ResultArrayAsInt;
import Std.Measurement.MResetZ;

// -----------------------------------------------------------------------------
// In-circuit error correction for the concatenated Steane code.
//
// Load AFTER ConcatenatedSteane.qs (it uses SteanePerm and
// EncodeConcatenatedSteane from that file).
//
// Idea: at every level the 7 sub-blocks act as the 7 qubits of a Steane code.
//   * Z-type check = Z on every physical qubit of the sub-blocks in the check
//     (this is the product of their logical Zs). Measured with an ancilla by
//     CNOT(data -> ancilla). It detects X errors.
//   * X-type check = X on every physical qubit of the sub-blocks in the check.
//     Measured with an |+> ancilla by CNOT(ancilla -> data). It detects Z errors.
//   * The 3 syndrome results form an integer s = c0 + 2*c1 + 4*c2.
//     s > 0 means outer code qubit (s-1) is flipped; the correction is a gate
//     (X or Z) on every physical qubit of that sub-block = logical X / Z.
// Lower levels are corrected first, then the level above them.
// -----------------------------------------------------------------------------

function SteaneChecks() : Int[][] {
    [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]]
}

/// Physical qubits of the sub-blocks that hold the given outer code qubits.
function BlockQubits(qs : Qubit[], m : Int, codeIdxs : Int[]) : Qubit[] {
    let perm = SteanePerm();
    mutable result : Qubit[] = [];
    for j in codeIdxs {
        let b = perm[j];
        set result += qs[b * m..(b + 1) * m - 1];
    }
    result
}

/// Measures the parity of Z over `data` with a fresh ancilla (detects X errors).
operation MeasureZParity(data : Qubit[]) : Result {
    use anc = Qubit();
    for q in data {
        CNOT(q, anc);
    }
    MResetZ(anc)
}

/// Measures the parity of X over `data` with a fresh ancilla (detects Z errors).
operation MeasureXParity(data : Qubit[]) : Result {
    use anc = Qubit();
    H(anc);
    for q in data {
        CNOT(anc, q);
    }
    H(anc);
    MResetZ(anc)
}

function SyndromeEquals(syn : Result[], value : Int) : Bool {
    mutable ok = true;
    for i in 0..2 {
        let expected = ((value >>> i) &&& 1) == 1 ? One | Zero;
        set ok = ok and (syn[i] == expected);
    }
    ok
}

/// One level of Steane correction on a register of 7 sub-blocks of size m.
operation CorrectSteaneLevel(qs : Qubit[], m : Int) : Unit {
    let perm = SteanePerm();

    // ---- X errors: Z-type checks, X correction ----
    mutable zSyn : Result[] = [];
    for row in SteaneChecks() {
        set zSyn += [MeasureZParity(BlockQubits(qs, m, row))];
    }
    for j in 0..6 {
        if SyndromeEquals(zSyn, j + 1) {          // syndrome j+1  <=>  outer qubit j faulty
            let b = perm[j];                      // static index
            ApplyToEach(X, qs[b * m..(b + 1) * m - 1]);
        }
    }

    // ---- Z errors: X-type checks, Z correction ----
    mutable xSyn : Result[] = [];
    for row in SteaneChecks() {
        set xSyn += [MeasureXParity(BlockQubits(qs, m, row))];
    }
    for j in 0..6 {
        if SyndromeEquals(xSyn, j + 1) {          // syndrome j+1  <=>  outer qubit j faulty
            let b = perm[j];                      // static index
            ApplyToEach(Z, qs[b * m..(b + 1) * m - 1]);
        }
    }
}

/// Hierarchical correction: lowest level first, then upwards.
operation CorrectConcatenatedSteane(qs : Qubit[], level : Int) : Unit {
    Fact(Length(qs) == 7^level, "Register must contain exactly 7^level qubits.");
    if level > 0 {
        let m = 7^(level - 1);
        for i in 0..6 {
            CorrectConcatenatedSteane(qs[i * m..(i + 1) * m - 1], level - 1);
        }
        CorrectSteaneLevel(qs, m);
    }
}

/// Prepare logical |0> (or |+>), encode, inject errors, CORRECT IN-CIRCUIT,
/// then measure the logical operator (Z-bar or X-bar) with an ancilla.
/// Returns Zero if the logical state survived, One on a logical error.
operation steane_D2(level : Int) : Result {
    let n = 7^level;
    use qs = Qubit[n];

    EncodeConcatenatedSteane(qs, level);

    addNoise(qs, n, 500);

    CorrectConcatenatedSteane(qs, level);

    // Logical measurement: Z-bar = Z on all qubits, X-bar = X on all qubits.
    let r = { MeasureZParity(qs) };
    ResetAll(qs);
    r
}

operation steane_D2_ref(level : Int) : Result {
    let n = 7^level;
    use qs = Qubit[n];

    EncodeConcatenatedSteane(qs, level);

    addNoise(qs, n, 32);
    // Logical measurement: Z-bar = Z on all qubits, X-bar = X on all qubits.
    let r = { MeasureZParity(qs) };
    ResetAll(qs);
    r
}