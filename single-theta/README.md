# Single theta

From the repository root, in a fresh Wolfram kernel:

```wl
Get["single-theta/load.wl"];
data = LoadBubblePaper[];
Keys[data]
data["OrderedDimensionlessResidues"]
data["MixedResidues"]
```

- research/ordered contains the ordered basis, CDE, limits, boundary vector and MPL solution. Its internal I[n] stores the coefficients of epsilon squared times the master vector.
- research/mixed and mixed.wl contain the mixed reduction and canonical system. The mixed boundary and MPL data are in physical/results.
- research/ibp and research/massless_kira contain reduction inputs and supporting scripts. For Kira jobs, decompress any ibp.kira.gz inputs into the corresponding userSystem directory first. The saved coefficients in physical/massless_phi3 allow the amplitude calculation to bypass these jobs.
- physical/massless_phi3 is the minimally coupled **chi** cubic calculation. Its crossing directory contains the finite coefficient. The classical/rebuild.py driver takes an empty output directory and uses Python, a C++17 compiler, GiNaC and CLN. The optional on-shell analysis uses PolyLogTools.
- numerics contains independent integral evaluations and reference values.

## Export from saved data

Run `wolframscript -file single-theta/export_results.wl` from the repository root. This reads the saved ordered and mixed series, the conformal sums before taking any delta limit and the two parts of the minimally coupled series. It restores the mixed Euler normalization and writes the five files in results/.

To recompute the conformal sums from saved inputs first, run each of these in a separate process from the repository root.

```sh
wolframscript -file single-theta/physical/checks/test_algebra.wl
wolframscript -file single-theta/physical/reductions.wl
wolframscript -file single-theta/physical/mixed_mpl.wl
wolframscript -file single-theta/physical/phi3_phi4.wl
wolframscript -file single-theta/export_results.wl
wolframscript -file checks/verify_results.wl
```
