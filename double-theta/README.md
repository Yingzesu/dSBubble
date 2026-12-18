# Double theta

This separate calculation is based on the Bubble calculation (revision `2668061`). Paths below are relative to double-theta/.

- reduction/bubble/generic/masters_t3.tsv lists the 17 generic masters. The direct CDE data in cde_direct/paperframe_direct_result.m use the sample values ε = 1/13 and δ = 7.
- 01-bubble/code/generic contains the numbered stages from symmetry export through amplitude assembly. The sym directory and reduction/bubble/symbubble cover symmetric kinematics. Saved diagonal results are in 01-bubble/results/dia-cde.
- common/paths.cfg configures local tools. Depending on the stage, the research drivers use Wolfram Language, dSIBP, WSL, Ratracer, FireFly, GiNaC or FastGPL. Set FASTGPL_HOME for the FastGPL driver.

## Standalone checks

With Python, SymPy, mpmath and python-flint installed, run from double-theta/ in a working copy. These scripts write local outputs.

```sh
python3 -B 01-bubble/code/generic/05_chi3_amplitude/0501_expand.py
python3 -B 01-bubble/code/generic/05_chi3_amplitude/0504_boundary.py
```

## Symmetric kinematics

The inputs letters.tsv and residues.tsv in 01-bubble/results/gee-cde/ were recovered from Bubble revision `4a99fb6`. Run the Wolfram scripts in 01-bubble/code/sym/ beginning with 02 and 03 in that order to reproduce the diagonal and parity data. These tables describe the ten-dimensional system used by these two scripts.

## Environment for the full amplitude calculation

The following describes the Windows/WSL drivers for the minimally coupled cubic bubble. The final comparison uses $\delta=7$. The single-theta result in [chi3.m](../results/chi3.m) retains general $\delta$. Keep the two calculation directories together because the epsilon-form check reads [the ordered CDE](../single-theta/research/ordered/cde.m).

### Host tools and dSIBP

Use Python on Windows and a Wolfram installation with `wolframscript`. The Python packages for the expansion and boundary checks can be installed with `python -m pip install sympy mpmath python-flint`. Run commands from a writable checkout on a local Windows drive. Several drivers convert drive letters into WSL mount paths and interpolate paths directly into shell commands. Choose simple directory names without spaces or shell metacharacters.

Download [dSIBP 1.0](https://github.com/J7C/dSIBP-Packages/tree/main/dSIBP-1.0) from the authors' [package repository](https://github.com/J7C/dSIBP-Packages). Keep `dSIBP.m` and `Kernel/` together. dSIBP generates the IBP relations. The reduction is performed separately by Rational Tracer.

In [common/paths.cfg](common/paths.cfg), set `PACKAGE_DIR` to the directory containing `dSIBP.m`. Relative paths start at **double-theta/**. For example, if dSIBP-Packages and dSBubble are siblings, use

```ini
PACKAGE_DIR = ../../dSIBP-Packages/dSIBP-1.0
```

Test the configured path in a fresh Wolfram kernel with the working directory set to double-theta/.

```wl
Get[ExpandFileName["common/paths.wl"]];
FileExistsQ[FileNameJoin[{P["PACKAGE_DIR"], "dSIBP.m"}]]
PrependTo[$Path, P["PACKAGE_DIR"]];
Needs["dSIBP`"]
```

The file check should return `True`. Resolve any package loading errors before running the export. The Wolfram and Python stages share `CHI3_AMPRT`, which defaults to `01-bubble/code/generic/05_chi3_amplitude/results_temp/`.

### Windows Subsystem for Linux

The reduction scripts invoke `wsl.exe` from Windows. The GPL drivers explicitly select `Ubuntu-22.04`, while the reduction drivers use the default distribution. Use the same environment for both, or adjust the distribution names in the drivers. On Linux or macOS the WSL calls and drive-letter conversion require adaptation.

Inside WSL, provide a `ratracer` executable with FireFly reconstruction support, a C++ compiler, CMake, Make, CLN and GiNaC development files. The fast evaluation also uses FastGPL. Check the environment from Windows PowerShell.

```powershell
wsl --list --verbose
wsl.exe bash -lc 'command -v ratracer && grep MemAvailable /proc/meminfo'
wsl -d Ubuntu-22.04 bash -lc 'command -v g++ && command -v cmake && command -v make'
```

Review these settings before launching a full job. The drivers have local constants in addition to the shared configuration.

| Location | Setting | Purpose |
| --- | --- | --- |
| [b2t_de_matrix.py](01-bubble/code/b2t_de_matrix.py) | WSL_ROOT | Scratch space for reduction jobs |
| [0507_gpl_eval.py](01-bubble/code/generic/05_chi3_amplitude/0507_gpl_eval.py) | WSL_DIST, WSL_JOB | GiNaC evaluation |
| [0508_fast_gpl.py](01-bubble/code/generic/05_chi3_amplitude/0508_fast_gpl.py) | WSL_DIST, WSL_JOB, WSL_FG | FastGPL evaluation and build |
| Windows environment | FASTGPL_HOME | Windows path to the FastGPL source tree if the WSL library is absent |
| Windows environment | B2T_RATRACER_THREADS, B2T_RATRACER_TIMEOUT | Defaults of 16 threads and 14,400 seconds |

**Use dedicated, writable scratch directories.** The original defaults are under `/root/000_working_space/dSibpCDE`. Change them to locations owned by your WSL user. The reduction scripts remove and recreate job directories. The FastGPL build can remove and recreate WSL_FG if the compiled library is missing. Keep your source checkout separate from these paths.

The 0502 reduction driver returns code 2 if WSL reports less than 24 GiB of available memory or at least four running ratracer processes. This check applies to the reduction job. Reading the exported formulas and running the standalone checks have much smaller requirements.

### Stage sequence and expected files

Work in [05_chi3_amplitude](01-bubble/code/generic/05_chi3_amplitude/). Run a Python stage with `python -B filename.py` and a Wolfram stage with `wolframscript -file run_filename.wl`. The supplied Wolfram wrappers load the scripts as UTF-8. Keep the default tag `mlchi3` for the downstream scripts. Within a row, run the listed drivers from left to right. Check each stage before proceeding.

| Stage | Drivers | Main outputs |
| --- | --- | --- |
| Expand the ordered integrand | `0501_expand.py` | `pp_expansion.tsv` |
| Generate the IBP system | `run_0502_export.wl`, `0502_translate.py`, `run_0502_defn.wl` | `integral_map.tsv`, manifest, definitions, equation files and `u_map.tsv` |
| Reduce and check the mixed terms | `0502_reduce.py`, `0503_mixed.py` | `co_mlchi3.tsv`, `mixed_family.tsv` |
| Construct the boundary vector | `0504_boundary.py` | Boundary series and comparison tables |
| Reduce differentiated integrals | `run_0505_dv2eps.wl`, `0505_reduce.py` | `co2eps_table.tsv` |
| Extract residues and solve the CDE | `run_0505_epsform.wl`, `0505_transport.py`, `0505b_nord6.py` | `residues_eps.m`, `wordsum.json`, `wordsum46.json` |
| Assemble the numerical SK sum | `0506_assemble.py` | `06_assemble/run_data_a.json`, `run_data_b.json`, `finals.json` |
| Compare the saved coefficients | [check_amplitude.py](01-bubble/test/check_massless_bubble/check_amplitude.py) | Comparison at $\delta=7$ |

The assembly imports the GPL evaluators, so configure them before running 0506. Generated tables and caches under `results_temp/` are excluded from Git. If a file is missing, check the producing stage and its output directory. In particular, the saved `co2_table.tsv` at fixed epsilon cannot replace `co2eps_table.tsv` with symbolic epsilon.

The standalone expansion, boundary and symmetric-kinematics checks were run separately. The complete WSL sequence above describes the dependencies in the drivers and has not been verified end to end on a fresh Windows installation.
