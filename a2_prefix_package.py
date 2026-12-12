"""Create the self-contained supplement from an explicit list of local files."""
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from a2_prefix_verify_all import DATA, PAPER, PROGRAMS, require

LOG = "a1_search_results/a2_prefix_validation.txt"
NOTES = ("A2_FOUR_THIRDS_README", "a2_prefix_four_thirds", "a2_prefix_optimization",
         "a2_prefix_certificate", "a2_optex_certificate", "a2_gapexp_constructive",
         "a2_gapexp_multi", "a2_signedmaj_one_negative", "a2_majority_cliques",
         "a2_weighted_cover")
NAMES = set(PROGRAMS + DATA + (LOG, PAPER+"four_thirds.pdf", "a2_majority_certificate.py",
                              "a2_prefix_package.py"))
NAMES.update(stem + ".md" for stem in NOTES)
ARCHIVE = ROOT / PAPER / "four_thirds_supplement.zip"


def sha(data):
    return sha256(data).hexdigest()


def make():
    content = {name: (ROOT / name).read_bytes() for name in sorted(NAMES)}
    log = content[LOG].decode("utf-8")
    require(log.strip().endswith("ALL_CHECKS_PASSED"), "Incomplete validation log")
    for name in PROGRAMS + DATA:
        require(f"{sha(content[name])} {name}" in log, f"Stale run for {name}")
    for name, data in content.items():
        if name.endswith(".md"):
            for ref in re.findall(r"\]\(([^)]+)\)", data.decode("utf-8")):
                if not ref.startswith(("https://", "#")):
                    require(ref.split("#")[0] in content, f"Broken link in {name}: {ref}")
    content["SHA256SUMS"] = "".join(f"{sha(data)}  {name}\n" for name, data in content.items()).encode("ascii")
    with TemporaryDirectory(dir=ARCHIVE.parent) as workspace:
        target = Path(workspace) / ARCHIVE.name
        with ZipFile(target, "w") as out:
            for name, data in content.items():
                info = ZipInfo(name, date_time=(2026,12,12,0,0,0))
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                out.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=9)
        with ZipFile(target) as archive:
            require(archive.namelist() == list(content), "Incorrect archive contents")
            for name, data in content.items():
                require(archive.read(name) == data, f"Corrupt entry {name}")
        target.replace(ARCHIVE)
    print(ARCHIVE.name, len(content), "files", ARCHIVE.stat().st_size, "bytes")
    print(sha(ARCHIVE.read_bytes()), ARCHIVE.name, flush=True)


def replay():
    with TemporaryDirectory(prefix="four-thirds-replay-") as work:
        where = Path(work) / "proof"
        with ZipFile(ARCHIVE) as archive:
            require(set(archive.namelist()) == NAMES | {"SHA256SUMS"}, "Unexpected zip content")
            archive.extractall(where)
        # Start outside the extracted directory so no check relies on the caller's cwd.
        subprocess.run([sys.executable, "-B", "-I", "-S", "-u", where/"a2_prefix_verify_all.py"],
                       cwd=work, check=True)
        print("ARCHIVE_REPLAY_PASSED", sha(ARCHIVE.read_bytes()))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="run the extracted verification suite")
    args = parser.parse_args()
    make()
    if args.replay:
        replay()
