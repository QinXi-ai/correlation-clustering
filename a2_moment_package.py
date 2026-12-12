"""Rebuild a deterministic companion zip from verified files.

The reference run is a separate file and is never rewritten by this script.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from a2_moment_verify_all import BASE_DIGEST, FILES, LOG, MANIFEST, PAPER, require

OUT = ROOT / PAPER / "moments_supplement.zip"


def make():
    data = {name: (ROOT / name).read_bytes() for name in sorted((*FILES, LOG))}
    log = data[LOG].decode("utf-8")
    require(log.rstrip().endswith("MOMENT_CHECKS_PASSED"), "Incomplete reference log")
    require(f"BASE_ARCHIVE_REPLAY_PASSED {BASE_DIGEST}" in log,
            "Run the reference driver with --with-base")
    for name in FILES:
        digest = sha256(data[name]).hexdigest()
        require(f"{digest} {name}" in log, f"Stale reference run for {name}")
        if name.endswith(".md"):
            for ref in re.findall(r"\]\(([^)]+)\)", data[name].decode("utf-8")):
                require(ref.startswith(("https://", "#")) or ref.split("#")[0] in data,
                        f"Broken link in {name}: {ref}")
    data[MANIFEST] = "".join(f"{sha256(d).hexdigest()}  {name}\n"
                             for name, d in data.items()).encode("ascii")
    with TemporaryDirectory(dir=OUT.parent) as tmp:
        path = Path(tmp) / OUT.name
        with ZipFile(path, "w") as archive:
            for name, payload in data.items():
                entry = ZipInfo(name, date_time=(2026, 12, 12, 0, 0, 0))
                entry.create_system = 3
                entry.external_attr = 0o100644 << 16
                archive.writestr(entry, payload, compress_type=ZIP_DEFLATED, compresslevel=9)
        with ZipFile(path) as archive:
            require(list(data) == archive.namelist(), "Unexpected archive contents")
            for name, payload in data.items():
                require(archive.read(name) == payload, f"Archive mismatch for {name}")
        path.replace(OUT)
    print(OUT.name, len(data), "files", OUT.stat().st_size, "bytes", flush=True)
    print(sha256(OUT.read_bytes()).hexdigest(), OUT.name, flush=True)


def replay():
    with TemporaryDirectory(prefix="moments-replay-") as tmp:
        target = Path(tmp) / "paper"
        with ZipFile(OUT) as archive:
            require(set(archive.namelist()) == set(FILES) | {LOG, MANIFEST},
                    "Unexpected files in zip")
            archive.extractall(target)
        subprocess.run([sys.executable, "-B", "-I", "-S", "-X", "utf8", "-u",
                        target/"a2_moment_verify_all.py", "--with-base"], cwd=tmp, check=True)
    print("MOMENTS_ARCHIVE_REPLAY_PASSED", sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true",
                        help="run the full verification on a fresh extraction")
    args = parser.parse_args()
    make()
    if args.replay:
        replay()
