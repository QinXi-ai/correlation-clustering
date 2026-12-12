"""Build a reproducible, flat archive containing all three manuscripts and checks."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a2_line_verify_all import FILES, LOG, MANIFEST, PAPER, ROOT, require, upstream

OUT = ROOT/PAPER/"a2_proofs.zip"


def build():
    data = upstream()
    log = (ROOT/LOG).read_text(encoding="utf8")
    require(log.rstrip().endswith("LINE_NOTE_CHECKS_PASSED"), "Incomplete line-graph receipt")
    for name in (*FILES, LOG):
        require(name not in data, f"Duplicate archive file {name}")
        payload = (ROOT/name).read_bytes()
        if name != LOG:
            require(sha256(payload).hexdigest()+" "+name in log, f"Stale receipt for {name}")
        data[name] = payload
    first = "A2_PROOFS_README.md"
    data = {name:data[name] for name in [first]+sorted(set(data)-{first})}
    for name,payload in data.items():
        if name.endswith(".md"):
            for ref in re.findall(r"\]\(([^)]+)\)", payload.decode("utf8")):
                require(ref.startswith(("#","https://","http://")) or ref.split("#")[0] in data,
                        f"Missing linked file {ref} in {name}")
    data[MANIFEST] = "".join(sha256(payload).hexdigest()+"  "+name+"\n"
                             for name,payload in data.items()).encode("ascii")
    with TemporaryDirectory(dir=OUT.parent) as folder:
        path = Path(folder)/OUT.name
        with ZipFile(path, "w") as z:
            for name,payload in data.items():
                info = ZipInfo(name, (2026,12,12,0,0,0))
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                z.writestr(info, payload, compress_type=ZIP_DEFLATED, compresslevel=9)
        with ZipFile(path) as z:
            require(z.namelist() == list(data) and z.testzip() is None, "Incorrect output list")
            for name,payload in data.items():
                require(z.read(name) == payload, f"Archive mismatch for {name}")
        path.replace(OUT)
    print(OUT.name,len(data),"files",OUT.stat().st_size,"bytes",flush=True)
    print(sha256(OUT.read_bytes()).hexdigest(),OUT.name,flush=True)


def replay():
    digest = sha256(OUT.read_bytes()).hexdigest()
    with TemporaryDirectory(prefix="a2-replay-") as folder:
        directory = Path(folder)/"extracted"
        with ZipFile(OUT) as z:
            z.extractall(directory)
        subprocess.run([sys.executable,"-B","-I","-S","-X","utf8","-u",
                        directory/"a2_line_verify_all.py","--all"],cwd=folder,check=True)
    require(digest == sha256(OUT.read_bytes()).hexdigest(), "Archive changed during replay")
    print("A2_COMPLETE_ARCHIVE_REPLAY_PASSED",digest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",action="store_true",help="verify a fresh extraction")
    args = parser.parse_args()
    build()
    if args.replay:
        replay()
