"""Rebuild both general-kinematics classical forms from the distributed GPL."""
import argparse
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

source = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path, help="new or empty work directory")
parser.add_argument("--ginac-prefix", type=Path, help="GiNaC and CLN installation prefix")
args = parser.parse_args()
work = args.output.resolve()
work.mkdir(parents=True, exist_ok=True)
if any(work.iterdir()):
    parser.error("choose an empty output directory")
scripts = work / "classical"
scripts.mkdir()
for path in source.glob("*.py"):
    shutil.copy2(path, scripts / path.name)
shutil.copy2(source.parent / "massless_phi3_eps0_result.m", work)
binary = work / "ginac" / "geval"
binary.parent.mkdir()
if args.ginac_prefix:
    prefix = args.ginac_prefix.resolve()
    flags = [f"-I{prefix}/include", f"-L{prefix}/lib", f"-Wl,-rpath,{prefix}/lib", "-lginac", "-lcln"]
else:
    flags = shlex.split(subprocess.check_output(["pkg-config", "--cflags", "--libs", "ginac"], text=True))
subprocess.run([*shlex.split(os.getenv("CXX", "c++")), "-std=c++17", "-O2", str(source / "ginac/geval.cpp"),
                "-o", str(binary), *flags], check=True)

def stage(name, *options, cwd=scripts):
    print(name, *options, flush=True)
    subprocess.run([sys.executable, str(scripts / name), *options], cwd=cwd, check=True)

stage("s0.py", cwd=work)
for name in ("step2", "numg", "admiss", "cands2", "step4"):
    stage(name + ".py")
for symmetric in (False, True):
    stage("step5.py", *(["--symmetric"] if symmetric else []))
    stage("step6.py")
    stage("step7.py")
    if symmetric:
        stage("step8.py")
        stage("step9.py")
        stage("step10.py")
    else:
        stage("step10.py", "--classical")
