"""Obtain the pinned build files of InstaPrism without executing downloaded code."""
from pathlib import Path, PurePosixPath
import argparse, hashlib
from urllib.request import urlopen

commit="7d3b57cde9342c5eac7282f4c2d8bff09f21e693"
url="https://raw.githubusercontent.com/humengying0907/InstaPrism/"+commit+"/"
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("dest",type=Path)
parser.add_argument("--verify-only",action="store_true")
opt=parser.parse_args()
if not opt.verify_only:
    opt.dest.mkdir(parents=True,exist_ok=False)
for row in Path(__file__).with_name('InstaPrism.sha256').read_text().splitlines():
    digest,rel=row.split('  ',1)
    f=opt.dest/PurePosixPath(rel)
    if not f.resolve().is_relative_to(opt.dest.resolve()):
        raise ValueError(rel)
    if opt.verify_only:
        b=f.read_bytes()
    else:
        with urlopen(url+rel,timeout=90) as res:
            b=res.read()
    if hashlib.sha256(b).hexdigest()!=digest:
        raise ValueError("Source mismatch in "+rel)
    if not opt.verify_only:
        f.parent.mkdir(exist_ok=True,parents=True)
        with f.open('xb') as out:
            out.write(b)
print("Build files verified against",commit)
