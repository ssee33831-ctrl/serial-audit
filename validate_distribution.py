"""Build and install the package offline in two fresh throwaway venvs.

Run with an analysis Python that already has all runtime dependencies. Specify
a second Python with pip, setuptools and wheel, or use the same Python for both.
This script never requests a dependency download. It leaves the project source
and existing environments untouched. Use an empty output path outside the code.
"""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--build-python", type=Path, default=Path(sys.executable))
parser.add_argument("--rscript", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
out = args.out.resolve()
out.mkdir(parents=True, exist_ok=False)
builder = args.build_python.absolute()
analysis = Path(sys.executable).absolute()
rscript = args.rscript.resolve()
env = dict(os.environ, PIP_NO_INDEX="1", PIP_DISABLE_PIP_VERSION_CHECK="1",
           PIP_NO_CACHE_DIR="1", PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1",
           OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
for name in ("PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV", "LC_ALL", "LC_CTYPE", "LANG"):
    env.pop(name, None)
log = out / "acceptance.log"


def note(s):
    with log.open("a", encoding="utf-8", newline="\n") as f:
        f.write(s.strip() + "\n")
    print(s.strip(), flush=True)


def run(cmd, cwd, *, visible=True):
    proc = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, stdin=subprocess.DEVNULL)
    trace = (proc.stdout + proc.stderr).decode("utf-8", errors="replace").replace("\r", "").strip()
    if proc.returncode:
        raise RuntimeError(f"{Path(cmd[0]).name} failed ({proc.returncode})\n{trace}")
    if visible and trace:
        note(trace)
    return trace


def py(exe, *cmd):
    return [str(exe), "-I", "-B", *map(str, cmd)]


def sites(exe, cwd):
    code = "import sysconfig;print(ascii(sysconfig.get_path('purelib')))"
    from ast import literal_eval
    return Path(literal_eval(run(py(exe, "-c", code), cwd, visible=False)))


def mount(dest, source):
    # The path file exists only inside a new temp venv. Escape non-ASCII paths.
    dest.write_text(f"import sys; sys.path.append({ascii(str(source))})\n", encoding="ascii")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


with TemporaryDirectory(prefix="sa_validation_") as td:
    tmp = Path(td)
    source = tmp / "src"
    source.mkdir()
    for name in ("pyproject.toml", "MANIFEST.in", "CITATION.cff", "LICENSE", "QUICKSTART.md"):
        shutil.copyfile(ROOT / name, source / name)
    shutil.copytree(ROOT / "serial_audit", source / "serial_audit",
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    note("Distribution checks. No index, no dependency installation. Runtime and build libraries reused.")
    run(py(builder, "-c", "import sys,importlib.metadata as m; print(sys.version); "
           "print({k:m.version(k) for k in ('pip','setuptools','wheel')})"), tmp)
    analysis_lib = sites(analysis, tmp)
    build_lib = sites(builder, tmp)
    dist = tmp / "dist"
    dist.mkdir()
    for kind, pattern in [("wheel", "*.whl"), ("sdist", "*.tar.gz")]:
        run(py(builder, "-c", f"from setuptools.build_meta import build_{kind}; "
               f"build_{kind}({ascii(str(dist))})"), source, visible=False)
        artifact, = dist.glob(pattern)
        shutil.copyfile(artifact, out / artifact.name)
        note(f"\n{kind}: {artifact.name} sha256={sha(artifact)}")
        home = tmp / kind
        run(py(analysis, "-m", "venv", "--without-pip", home), tmp)
        envpy = home / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        local = sites(envpy, tmp)
        if not local.resolve().is_relative_to(home.resolve()):
            raise RuntimeError("Site directory outside temporary environment.")
        mount(local / "analysis.pth", analysis_lib)
        mount(local / "build.pth", build_lib)
        run(py(envpy, "-c", "from importlib.util import find_spec; "
               "assert find_spec('serial_audit') is None"), tmp)
        run(py(builder, "-m", "pip", "--isolated", "--python", envpy, "install", "--no-index",
               "--no-cache-dir", "--disable-pip-version-check", "--no-deps", "--no-build-isolation",
               "--no-compile", artifact), tmp, visible=False)
        (local / "build.pth").unlink()
        note("Fresh venv, package absent before install. Console entry and module checked outside source.")
        run(py(envpy, "-c",
               "import sys,shutil,importlib.metadata as m,serial_audit as s;"
               "from pathlib import Path;"
               "d=Path(s.__file__).resolve().parent;"
               "assert d.is_relative_to(Path(sys.prefix).resolve());"
               "assert s.__version__==m.version('serial-audit')=='1.4.0';"
               "print(sys.version);print({k:m.version(k) for k in "
               "('serial-audit','numpy','pandas','scipy','statsmodels','anndata','h5py')});"
               "shutil.copytree(d/'examples','example')"), home)
        installed = local / "serial_audit"
        files = [p for p in (source / "serial_audit").rglob("*") if p.is_file()]
        for p in files:
            if sha(p) != sha(installed / p.relative_to(source / "serial_audit")):
                raise ValueError("Changed installed file: " + p.name)
        note(f"Package source bytes checked against installed files: {len(files)}")
        demo = home / "example"
        run(py(envpy, "-m", "serial_audit", "--version"), demo)
        run(py(envpy, "-m", "unittest", "-v", "serial_audit.test_package"), demo)
        run(py(envpy, "check_cli.py"), demo)
        env["SA_PYTHON"] = str(envpy)
        run([str(rscript), "--vanilla", "check_bridge.R"], demo)
        run(py(envpy, "check_anndata.py"), demo)
        note(f"PASS {kind}.")
note("PASS wheel and source distribution. Temporary venvs removed.")
manifest = [f"{sha(p)}  {p.name}" for p in sorted(out.iterdir()) if p.is_file()]
(out / "SHA256SUMS.txt").write_text("\n".join(manifest) + "\n", encoding="utf-8", newline="\n")
