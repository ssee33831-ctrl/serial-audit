"""Build and install the package offline in two fresh throwaway venvs.

Use an analysis Python with the runtime dependencies and AnnData, plus R with
SummarizedExperiment. Run this script from a complete repository checkout. Specify
a second Python with pip, setuptools and wheel, or use the same Python for both.
This script never requests a dependency download. It leaves the project source
and existing environments untouched. Use a new output path outside the code.
For a repeat test, point --artifacts at existing packages and --checksums at
their previously verified checksum list. Both input hashes are checked first.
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
VERSION = "1.5.0"
ARTIFACTS = {"wheel": f"serial_audit-{VERSION}-py3-none-any.whl",
             "sdist": f"serial_audit-{VERSION}.tar.gz"}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--build-python", type=Path, default=Path(sys.executable))
parser.add_argument("--rscript", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
parser.add_argument("--artifacts", type=Path, help="Reuse the existing wheel and source archive.")
parser.add_argument("--checksums", type=Path, help="SHA256SUMS.txt from the trusted build.")
args = parser.parse_args()
if args.checksums and not args.artifacts:
    parser.error("--checksums requires --artifacts")
if args.artifacts:
    args.artifacts = args.artifacts.resolve()
    manifest = args.checksums or args.artifacts / "SHA256SUMS.txt"
    recorded = {}
    for row in manifest.read_text(encoding="utf-8-sig").splitlines():
        if not row.strip():
            continue
        digest, name = row.split(None, 1)
        name = name.removeprefix("*")
        if name in recorded:
            parser.error("Duplicate checksum entry: " + name)
        recorded[name] = digest.lower()
    for name in ARTIFACTS.values():
        if hashlib.sha256((args.artifacts / name).read_bytes()).hexdigest() != recorded.get(name):
            parser.error("No matching trusted SHA-256 digest for " + name)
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


def payload(folder):
    return {p.relative_to(folder): sha(p) for p in folder.rglob("*")
            if p.is_file() and "__pycache__" not in p.parts}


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
    for kind, name in ARTIFACTS.items():
        artifact = dist / name
        if args.artifacts:
            shutil.copyfile(args.artifacts / name, artifact)
            if sha(artifact) != recorded[name]:
                raise RuntimeError("Input distribution changed: " + name)
        else:
            run(py(builder, "-c", f"from setuptools.build_meta import build_{kind}; "
                   f"build_{kind}({ascii(str(dist))})"), source, visible=False)
            shutil.copyfile(artifact, out / name)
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
               f"assert s.__version__==m.version('serial-audit')=={VERSION!r};"
               "print(sys.version);print({k:m.version(k) for k in "
               "('serial-audit','numpy','pandas','scipy','statsmodels','anndata','h5py')});"
               "shutil.copytree(d/'examples','example')"), home)
        installed = local / "serial_audit"
        files = payload(source / "serial_audit")
        installed_files = payload(installed)
        if files != installed_files:
            bad = sorted(str(k) for k in files.keys() | installed_files.keys()
                         if files.get(k) != installed_files.get(k))
            raise ValueError("Installed package differs from source: " + ", ".join(bad))
        note(f"Package source bytes checked against installed files: {len(files)}")
        demo = home / "example"
        if run(py(envpy, "-m", "serial_audit", "--version"), demo) != "serial-audit " + VERSION:
            raise RuntimeError("Module version mismatch.")
        suites = ["serial_audit." + p.stem for p in sorted(installed.glob("test_*.py"))]
        if not {"serial_audit.test_package", "serial_audit.test_reviewed"}.issubset(suites):
            raise RuntimeError("Required tests missing from installed package.")
        tests = run(py(envpy, "-m", "unittest", "-v", *suites), demo)
        if "Ran 0 tests" in tests or "skipped=" in tests:
            raise RuntimeError("The full release suite requires the optional analysis dependencies.")
        run(py(envpy, "-m", "serial_audit.example_measured"), demo)
        run(py(envpy, "check_cli.py"), demo)
        marker = envpy.parent / ("serial-audit-marker.exe" if os.name == "nt" else "serial-audit-marker")
        if run([str(marker), "--version"], demo) != VERSION:
            raise RuntimeError("Marker command version mismatch.")
        run([str(marker), str(ROOT / "synthetic.tsv"), "DEMO", "marker.tsv"], demo)
        run(py(envpy, "-c", "import pandas as pd; a=pd.read_table('marker.tsv'); "
               f"b=pd.read_table({ascii(str(ROOT / 'expected.tsv'))}); "
               "pd.testing.assert_frame_equal(a,b,rtol=1e-8,atol=1e-9)"), demo)
        note("PASS installed marker command against the synthetic reference table.")
        env["SA_PYTHON"] = str(envpy)
        run([str(rscript), "--vanilla", "check_bridge.R"], demo)
        run(py(envpy, "check_anndata.py"), demo)
        note(f"PASS {kind}.")
note("PASS wheel and source distribution. Temporary venvs removed.")
manifest = [f"{sha(p)}  {p.name}" for p in sorted(out.iterdir()) if p.is_file()]
(out / "SHA256SUMS.txt").write_text("\n".join(manifest) + "\n", encoding="utf-8", newline="\n")
