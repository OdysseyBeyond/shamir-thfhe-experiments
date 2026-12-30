# Asynchronous Shamir-Based Threshold FHE

Numerical experiments for *Asynchronous Shamir-Based Threshold FHE: Smaller Moduli and Strong Simulation Security*.

This repository reproduces the interpolation bounds, coefficient examples, and storage calculations in the extended manuscript. The scripts run locally and require no input files.

## Reproduce the tables

Python 3.9 or newer is sufficient for these commands. They use only the standard library.

```sh
python revised_comparisons.py --table1
python revised_comparisons.py
```

- **Table 1** uses 512 real parties and rounds the base-2 logarithm of each bound up to an integer. The BFM+25 lemma requires a multiple of six points. Its 516-point row meets this condition. The 512-point row evaluates the formula outside the hypotheses and is labeled accordingly.
- **Table 2** gives the common coefficient widths for the two BFV constructions. The second CSV block gives the corresponding packed sizes in bytes at threshold `t = n/2`. At `(n,t) = (16,8)`, the width is 210 bits. The two key shares occupy 430,080 and 860,160 bytes per party, respectively. One decryption share occupies 430,080 bytes in either construction.

The parameters for Table 2 are ring degree `N = 2^14`, plaintext modulus `p = 257`, evaluation-error bound `2^40`, and flooding parameter `128`. A packed ring element at coefficient width `b` occupies `N b / 8` bytes. The fixed ring degree isolates the effect of changing the number of parties. The resulting widths describe sufficient modulus thresholds, with no claim that the same degree achieves a particular security level at every width.

## Generate the plots

Run the commands from the repository root in a Python environment with the dependencies in [requirements.txt](requirements.txt). The scripts write to `output/` using a noninteractive plotting backend.

```sh
python -m pip install -r requirements.txt
python plot_virtual_points.py
python plot_tightness.py
python plot_comparisons.py
```

| Script | Result |
| --- | --- |
| [plot_virtual_points.py](plot_virtual_points.py) | Virtual-point shift at spacing 512 with 48 additional points. Prints the examples at thresholds 360 and 452. |
| [plot_tightness.py](plot_tightness.py) | Section 6.1. Six plots for integer and monomial points at 128, 256, and 512 parties. Prints the gap ranges and the two examples at 512 parties. |
| [plot_comparisons.py](plot_comparisons.py) | Section 6.2. Four heatmaps with a common logarithmic color scale and a threshold comparison for 512 parties. |

The plot scripts reproduce the numerical data using Matplotlib. The manuscript uses its own typesetting for some figures. To export the Section 6.2 data, run

```sh
python revised_comparisons.py --heatmap grid.csv --slice slice.csv
```

The grid contains 130,816 even pairs with `4 <= n <= 1024` and `2 <= t < n`. The slice contains all 510 thresholds from 2 through 511. CSV entries give logarithms in bits before rounding to integer widths.

## Check the results

```sh
python -m unittest -v
```

The tests cover all entries in both tables, the packed-size example, the reported coefficient gaps, the virtual-point example, and arithmetic identities in the ring. [ring.py](ring.py) and [instances.py](instances.py) use integer arithmetic for monomial coefficients before modular reduction. [bounds.py](bounds.py) and [revised_comparisons.py](revised_comparisons.py) evaluate logarithms numerically. Gaps are computed before rounding.

Tested with Python 3.12, NumPy 2.3.5, Matplotlib 3.10.8, and mpmath 1.3.0.
