"""
rrkm.py  -  RRKM rate constants from vibrational frequencies, kept simple.

    k(E) = N_ts(E - E0) / ( h * rho(E) )

    N_ts : sum of states of the transition state (how many TS states have energy <= E - E0)
    rho  : density of states of the reactant      (how many reactant states per cm^-1 at E)

Everything is in cm^-1. With rho in states per cm^-1, the formula becomes k(E) = c * N_ts / rho
with c = speed of light in cm/s, so k comes out in s^-1.

Works for ANY number of vibrational modes and ANY energy grain (bin width) dE.
Only needs numpy. Run `python rrkm.py` for a worked example.

Authors: Philips Kumar Rai and Aditya Barman
"""
import itertools
import numpy as np

C_LIGHT = 2.99792458e10   # speed of light, cm/s


# ----------------------------------------------------------------------------------------------
# 1. Brute-force counting: list every state explicitly (clear, but slow for many modes)
# ----------------------------------------------------------------------------------------------
def brute_force_count(freqs, E_max, dE=1):
    """Number of vibrational states in each energy bin, by listing all quantum numbers.

    freqs : list of harmonic frequencies (cm^-1)
    E_max : highest energy of interest (cm^-1)
    dE    : bin width (cm^-1); bin i holds states with i*dE <= E < (i+1)*dE

    Returns g, an integer array: g[i] = number of states in bin i.
    """
    nbins = int(E_max // dE) + 1
    g = np.zeros(nbins, dtype=np.int64)
    # every mode can hold n = 0, 1, 2, ... quanta, as long as n * freq <= E_max
    quantum_number_ranges = [range(int(E_max // f) + 1) for f in freqs]
    for quanta in itertools.product(*quantum_number_ranges):          # e.g. (n1, n2, n3)
        E = sum(n * f for n, f in zip(quanta, freqs))                 # E = n1*f1 + n2*f2 + ...
        if E <= E_max:
            g[int(E // dE)] += 1
    return g


# ----------------------------------------------------------------------------------------------
# 2. Beyer-Swinehart counting: the same numbers, without listing the states
# ----------------------------------------------------------------------------------------------
def beyer_swinehart(freqs, E_max, dE=1, kind="density"):
    """Beyer-Swinehart direct count of harmonic-oscillator states.

    kind = "density": start from [1, 0, 0, ...]  -> g[i] = number of states in bin i
    kind = "sum"    : start from [1, 1, 1, ...]  -> N[i] = number of states with energy <= bin i

    The whole algorithm, for each mode of frequency f (in bins):
        for i from f to the end:  T[i] += T[i - f]
    i.e. "a state at energy E is either an old state at E, or a state at E - f plus one more quantum of f".
    Because T[i - f] has already been updated, 2, 3, ... quanta of the same mode are counted automatically.

    Frequencies are rounded to the nearest multiple of dE (use dE = 1 cm^-1 for exact counts).
    """
    nbins = int(E_max // dE) + 1
    T = np.zeros(nbins, dtype=np.int64)
    if kind == "density":
        T[0] = 1            # only the ground state, at E = 0
    elif kind == "sum":
        T[:] = 1            # the ground state lies at or below every energy
    else:
        raise ValueError("kind must be 'density' or 'sum'")

    for f in freqs:
        f_bins = int(round(f / dE))
        if f_bins < 1:
            raise ValueError(f"frequency {f} cm^-1 is smaller than the bin width {dE} cm^-1")
        for i in range(f_bins, nbins):
            T[i] += T[i - f_bins]
    return T


def sum_of_states(freqs, E_max, dE=1):
    """N(E): number of states with energy <= E, for E = 0, dE, 2dE, ..., E_max."""
    return beyer_swinehart(freqs, E_max, dE, kind="sum")


def density_of_states(freqs, E_max, dE=1, window=None):
    """rho(E) in states per cm^-1.

    window = None : rho = (states in the bin) / dE
    window = W    : rho = (states between E - W/2 and E + W/2) / W, a smoother estimate.
                    Useful for small molecules, whose states are sparse (many empty bins).
    """
    g = beyer_swinehart(freqs, E_max, dE, kind="density").astype(float)
    if window is None:
        return g / dE
    w = max(1, int(round(window / dE)))
    return np.convolve(g, np.ones(w), mode="same") / (w * dE)


# ----------------------------------------------------------------------------------------------
# 3. RRKM rate constant
# ----------------------------------------------------------------------------------------------
def rrkm_rate(freqs_reactant, freqs_ts, E0, E_max, dE=1, window=None):
    """Microcanonical RRKM rate constant k(E) in s^-1.

    freqs_reactant : real frequencies of the reactant (cm^-1)
    freqs_ts       : real frequencies of the transition state; leave out the imaginary one (cm^-1)
    E0             : zero-point-corrected barrier height (cm^-1)
    window         : optional smoothing window for rho (cm^-1), see density_of_states()

    Returns (E, k): energies (cm^-1) and k(E) (s^-1). k = 0 below the barrier and where rho = 0.
    """
    E = np.arange(int(E_max // dE) + 1) * dE
    rho = density_of_states(freqs_reactant, E_max, dE, window)
    N_ts = sum_of_states(freqs_ts, E_max, dE)

    shift = int(round(E0 / dE))                  # N_ts must be read at E - E0
    N_ts_shifted = np.zeros(len(E))
    if shift < len(E):
        N_ts_shifted[shift:] = N_ts[:len(E) - shift]

    k = np.zeros(len(E))
    ok = rho > 0
    k[ok] = C_LIGHT * N_ts_shifted[ok] / rho[ok]
    return E, k


# ----------------------------------------------------------------------------------------------
# Worked example (the toy system of the original scripts)
# ----------------------------------------------------------------------------------------------
if __name__ == "__main__":
    freq_rc = [200, 400, 700]     # reactant complex, cm^-1
    freq_ts = [200, 500]          # transition state, cm^-1 (one mode fewer: it became the reaction coordinate)
    E_max, dE = 1000, 100

    g_bf = brute_force_count(freq_rc, E_max, dE)
    g_bs = beyer_swinehart(freq_rc, E_max, dE, "density")
    assert np.array_equal(g_bf, g_bs), "brute force and Beyer-Swinehart disagree!"

    N_rc = sum_of_states(freq_rc, E_max, dE)
    N_ts = sum_of_states(freq_ts, E_max, dE)
    print("Reactant 200/400/700 cm^-1, TS 200/500 cm^-1, bins of 100 cm^-1\n")
    print(f"{'E':>6} {'g_rc':>6} {'N_rc':>6} {'N_ts':>6}")
    for i in range(len(g_bs)):
        print(f"{i*dE:>6} {g_bs[i]:>6} {N_rc[i]:>6} {N_ts[i]:>6}")
    print("\nBrute force and Beyer-Swinehart give identical counts.")

    # RRKM on a fine 1 cm^-1 grid, rho averaged over a 200 cm^-1 window (few states -> sparse spectrum)
    E, k = rrkm_rate(freq_rc, freq_ts, E0=0, E_max=3000, dE=1, window=200)
    for Ei in (600, 1000, 2000):
        print(f"k(E = {Ei} cm^-1, E0 = 0) = {k[Ei]:.3e} s^-1")
