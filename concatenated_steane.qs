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
    for i in 0..n-1 {
        for k in 0..32 {
            H(qs[i]); H(qs[i]); 
        }
    }

    return MResetEachZ(qs);
}




//operation steane_D2(level : Int,) : Result {
//    let n = 7^level;
//    use qs = Qubit[n];
//    EncodeConcatenatedSteane(qs, level);

    // Inject errors
//    for i in 0..n-1 {
//        for k in 0..32 {
//            H(qs[i]); H(qs[i]); 
//        }
//    }

    //CorrectConcatenatedSteane(qs, level);

    //return MResetEachZ(qs);
//}












