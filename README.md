# rrkm-sum-and-density

This code demonstrates the calculation of the "sum of states" and the "density of states" for a simple molecule with "three vibrational modes". It shows two methods of "exact counting" of the states:
1. Brute Force Counting  
2. Beyer-Swinehart Algorithm
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Note for a reader: This code is not one of the most efficient code in the world. It is intentionally kept simple, so that readers can clearly see how the sum as well as density of 
state counting works in an RRKM rate calculation. The purpose is to learn the logic by hand (and then through code), not to build a production-level tool. One can add more 
vibrational modes, optimize the algorithms, or even extend the methods for larger systems.


--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
## Tutorial notebook: `RRKM_Beyer_Swinehart_tutorial.ipynb`

A short notebook:
1. **Counting states:** brute force vs the Beyer–Swinehart algorithm on a hand-sized example (they agree).
2. **RRKM k(E)** for a 9-mode model molecule with two competing channels, a tight and a loose transition state (one figure: the loose channel overtakes at high energy).
3. **What k(E) means and when it fails:** lifetime 1/k, single-exponential decay, the fast-IVR assumption, and non-RRKM examples (Cl⁻···CH₃Cl, HO₃).
4. **Your molecule:** swap in your own frequencies and barrier.

Further reading: A. C. Mansell, D. J. Kahle, D. J. Bellert, The Mathematica Journal 19 (2017), doi:10.3888/tmj.19-5.

Run it locally with `pip install -r requirements.txt` and `jupyter notebook`, or open it in Google Colab:
https://colab.research.google.com/github/philipsrai/rrkm-sum-and-density/blob/main/RRKM_Beyer_Swinehart_tutorial.ipynb

## Clean reusable code: `rrkm.py`

A tidied-up, general replacement for the original counting scripts (`BS-count.py` and `direct-count.py`, still available in the git history). It works for any number of modes and any grain size, and stays short and commented. `manual.txt` explains the counting by hand:

| function | what it does |
|---|---|
| `brute_force_count(freqs, E_max, dE)` | lists every state explicitly (any number of modes) |
| `beyer_swinehart(freqs, E_max, dE, kind)` | the same counts without listing states; `kind="density"` starts from `[1,0,0,…]`, `kind="sum"` from `[1,1,1,…]` |
| `sum_of_states`, `density_of_states` | N(E) and ρ(E) (states per cm⁻¹, optional smoothing window) |
| `rrkm_rate(freqs_reactant, freqs_ts, E0, E_max, dE, window)` | k(E) = N‡(E−E0) / hρ(E) in s⁻¹ |

```python
from rrkm import rrkm_rate
E, k = rrkm_rate([300, 450, 700, 950, 1100, 1300, 1600, 2900, 3000],   # reactant frequencies, cm^-1
                 [350, 500, 750, 1000, 1150, 1400, 2900, 3000],        # TS frequencies (imaginary mode removed)
                 E0=15000, E_max=50000, dE=1, window=100)
```

`python rrkm.py` runs the toy example and checks that brute force and Beyer–Swinehart agree.
