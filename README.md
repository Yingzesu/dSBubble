# dSBubble

Analytic results and calculation files for the one-loop two-site bubble contribution to cosmological correlators in de Sitter space.

**Jiaqi Chen, Bo Feng and Yingze Su**  
[Canonical Differential Equations for the Massless Bubble Cosmological Correlator Family](https://arxiv.org/abs/2611.39591) · [Paper (PDF)](https://arxiv.org/pdf/2611.39591)

## Where to start

| Goal | Start here | Requirements |
| --- | --- | --- |
| Read the analytic results | [Five standalone expressions](results/) | Wolfram Language |
| Inspect the basis, boundary data and canonical differential equations (CDEs) | [Data loader](single-theta/load.wl) | Wolfram Language |
| Check the exported formulas | [Result checks](checks/verify_results.wl) | Wolfram Language |
| Evaluate sample integrals independently | [Direct integration](single-theta/checks/direct.py) | Python and mpmath |
| Rebuild the exports from saved calculations | [Single-theta guide](single-theta/README.md) | Wolfram Language |
| Study the alternative reduction and numerical checks | [Double-theta guide](double-theta/README.md) | Depends on the stage |

The five files in **results/** can be downloaded individually. No TeX sources, IBP software or Windows Subsystem for Linux (WSL) are needed to use them. Commands below assume that the current directory is the repository root. In Mathematica, use `SetDirectory["/path/to/dSBubble"]` first.

## 1. Analytic results

Each `.m` file returns a Wolfram Language association. Its integer keys are powers of the dimensional regulator $\epsilon$ at fixed $\delta$. A key of zero selects the finite coefficient. The files contain expressions that can be read with `Get`.

| File | Coefficient at each key | Powers of $\epsilon$ |
| --- | --- | --- |
| [ordered_masters.m](results/ordered_masters.m) | Vector of ten ordered $(++)$ master integrals | −2, −1, 0, 1 |
| [mixed_masters.m](results/mixed_masters.m) | Vector of seven mixed $(+-)$ master integrals | −2, −1, 0, 1 |
| [phi4.m](results/phi4.m) | Reduced Schwinger–Keldysh (SK) sum for conformally coupled $\phi^4$ | −1, 0 |
| [phi3.m](results/phi3.m) | Reduced SK sum for conformally coupled $\phi^3$ | −2, −1, 0 |
| [chi3.m](results/chi3.m) | Reduced SK sum for minimally coupled $\chi^3$ | −3, −2, −1, 0 |

### Read a master integral

Start a fresh kernel so that the symbols in the files have no assigned values.

```wl
mixed = Get["results/mixed_masters.m"];
Keys[mixed]
Dimensions[Values[mixed]]
mixed[-1][[3]]
```

The first two outputs are `{-2, -1, 0, 1}` and `{4, 7}`. The last line selects the coefficient of $1/\epsilon$ in the third mixed master. The order of the indices matters. To reconstruct the Laurent polynomial of that master, use

```wl
Sum[ep^n mixed[n][[3]], {n, -2, 1}]
```

Here `GPL[{a1,...,an},z]` represents the Goncharov polylogarithm $G(a_1,\ldots,a_n;z)$. It is a formal symbol, so applying `N` alone will leave GPLs unevaluated. The three reduced sums use built-in logarithms and classical polylogarithms.

### Evaluate a reduced sum

```wl
chi = Get["results/chi3.m"];
point = {E1 -> 4, E2 -> 2, delta -> 3/7};
N[chi[0] /. point, 30]
N[Values[chi] /. point, 30]
```

The first evaluation gives the finite coefficient, approximately `17241.6995381799628338813663439` at this point. The second gives all four coefficients in ascending order of the power of $\epsilon$. Exact rational input preserves precision. Replace the filename with `phi3.m` or `phi4.m` to evaluate a conformal example.

### Kinematics and normalization

The spatial dimension is $d=3-2\epsilon$. The parameter $\delta$ enters through the shift $\delta\epsilon$ in each vertex time power. The results retain the dependence on $\delta$ through the orders listed above.

- The master vectors use $u=E_2/E_1$ and $v=p/E_2$ in the region $0<u,v<1$.
- The reduced sums use energies in units of $p$. The displayed branch has `E1 > E2 > 1`. Exchange the energies for the reverse ordering. For coincident energies or on-shell points, take the appropriate limit before numerical evaluation.
- The overall correlator prefactor is factored out of the reduced sums. Restoring the scale can mix pole coefficients into the finite term. See [conventions and scale factors](docs/conventions.md) for each series.

## 2. Basis, CDEs and boundary data

In a fresh kernel, load the data for the single-theta calculation.

```wl
Get["single-theta/load.wl"];
data = LoadBubblePaper[];
Keys[data]
data["OrderedBasis"]
data["MixedResidues"]
data["BoundaryLaurentCoefficients"]
```

The loader distinguishes the dimensionless and dimensionful ordered residues. Its internal ordered MPL coefficients use an overall factor of $\epsilon^2$. The top-level exports use the Laurent powers directly. The [mixed boundary data](single-theta/physical/results/mixed_boundary.m) are available separately.

## 3. Checks and regeneration

Run these checks independently from a terminal.

```sh
wolframscript -file checks/verify_results.wl
python3 -m pip install mpmath
python3 -B single-theta/checks/direct.py
```

The Wolfram check tests vector sizes, selected leading coefficients, both conformal sums through the finite term at three kinematic points, and numerical evaluation of the minimally coupled sum. The Python check compares four direct integral evaluations with saved values. Neither check reads the paper.

To regenerate **results/** from the saved single-theta data, run the following in a working copy. The first command overwrites all five exports.

```sh
wolframscript -file single-theta/export_results.wl
wolframscript -file checks/verify_results.wl
```

## 4. Calculation workflows

**[Single theta](single-theta/README.md)** separates the time orderings and treats the mixed component independently. This directory contains the reduction inputs, CDEs, boundary conditions, multiple polylogarithm solutions and physical SK sums used in the five exports. The guide gives the order of the scripts for recomputing the conformal sums from saved inputs.

**[Double theta](double-theta/README.md)** contains an alternative calculation with a 17-master generic basis, symmetric kinematics and a numerical check of the minimally coupled cubic amplitude at $\delta=7$. The expansion and boundary checks run with Python on their own. The full reduction uses [dSIBP 1.0](https://github.com/J7C/dSIBP-Packages/tree/main/dSIBP-1.0) and external reduction tools. See the [WSL setup and stage sequence](double-theta/README.md#environment-for-the-full-amplitude-calculation) before running the drivers.

The large double-theta intermediate tables and numerical caches are generated locally. The full Windows/WSL workflow has not been rerun end to end from this distribution. The top-level results can be regenerated without these files.

## 5. Citation

If you use these results, please cite the [bubble paper](https://arxiv.org/abs/2611.39591). If you use dSIBP to generate the IBP systems, please also cite the [dSIBP paper](https://arxiv.org/abs/2611.04732).

```bibtex
@article{ChenFengSu2026Bubble,
  author = {Chen, Jiaqi and Feng, Bo and Su, Yingze},
  title = {Canonical Differential Equations for the Massless Bubble Cosmological Correlator Family},
  year = {2026},
  eprint = {2611.39591},
  archivePrefix = {arXiv},
  primaryClass = {hep-th}
}
```
