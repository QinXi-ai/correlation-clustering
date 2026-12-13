"""Verify the line-graph note, optionally including both earlier supplements.

Run with Python 3.10+ and the standard library. No network or solver is used.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import platform
import re
import subprocess
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
PAPER = "a2_line_moment_paper/"
TEX = tuple(PAPER + stem + ".tex" for stem in
            ("line_moments", "complete", "compact", "hosts", "six"))
LOG = "a1_search_results/a2_line_validation.txt"
MANIFEST = "A2_SHA256SUMS"
ARCHIVES = {
    "a2_four_thirds_paper/four_thirds_supplement.zip":
        "1af768daf14964f0f55fcabdd14264860d2b92cd982e272bbc2bdd3d85c07da8",
    "a2_moment_paper/moments_supplement.zip":
        "a57611fcf88b19d7c90ca8e8105b4ad63ef81f8143ac2ca9e33eb67c28744412",
}
REPLAYS = {
    "a1_search_results/a2_prefix_archive_replay.txt":
        "cf82a8ce47b0188145c3e3cc92c0b46c7519963be16776ca5416f556fb7e4b6b",
    "a1_search_results/a2_moment_archive_replay.txt":
        "fb54c0a4963a9ab71b3aed5993419b2d8fd9233ba36c42b9e4dd4824cb874e26",
}
CHECKS = {
    "a2_line_six_check.py": ("LINE_SIX_CHECKS_PASSED", "14 equations",
        "Lipschitz bound 18432", "determinant digits 427", "5633262238194307490789163888969241"),
    "a2_line_seven_check.py": ("LINE_SEVEN_CHECKS_PASSED", "751/1280",
        "1330 item triples", "rank 126"),
    "a2_line_moment_check.py": ("LINE_MOMENT_CHECKS_PASSED", "K_8", "K_9", "K_10"),
    "a2_line_spectral_check.py": ("LINE_SPECTRAL_CHECKS_PASSED",
        "Conflict graphs K4..K11", "Slot cases", "(256, -33)"),
}
FILES = (*TEX, PAPER+"line_moments.pdf", *CHECKS, "a2_line_verify_all.py",
         "a2_line_package.py", "A2_PROOFS_README.md")


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def upstream():
    """Check the frozen archives before using their embedded manifests or code."""
    data = {}
    for name, expected in {**ARCHIVES, **REPLAYS}.items():
        data[name] = (ROOT/name).read_bytes()
        require(sha256(data[name]).hexdigest() == expected, f"Unexpected upstream file {name}")
    for name in ARCHIVES:
        with ZipFile(ROOT/name) as archive:
            require(archive.testzip() is None, f"Archive corruption in {name}")
            for key in archive.namelist():
                payload = archive.read(key)
                require(key not in data or data[key] == payload, f"Conflicting copies of {key}")
                if key not in ("SHA256SUMS", "MOMENTS_SHA256SUMS") or (ROOT/key).exists():
                    require((ROOT/key).read_bytes() == payload, f"Different local copy of {key}")
                data[key] = payload
    return data


def integrity():
    digests = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sorted(FILES)}
    for name, checksum in digests.items():
        print(checksum, name)
    texts = [(ROOT/name).read_text(encoding="utf8") for name in TEX]
    body = "\n".join(texts)
    require(re.findall(r"\\input\{(\w+)\}", texts[0]) == [Path(f).stem for f in TEX[1:]],
            "Unexpected TeX input files")
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", body))
    labels = re.findall(r"\\label\{([^}]+)\}", body)
    require(len(set(labels)) == len(labels) and refs <= set(labels), "Invalid cross reference")
    require(all(s in body for s in CHECKS), "Unlisted check file")
    require("5633262238194307490789163888969241" in body, "K6 endpoint mismatch")
    manifest = ROOT/MANIFEST
    if manifest.exists():
        missing = set(FILES) | {LOG} | set(upstream())
        for line in manifest.read_text(encoding="ascii").splitlines():
            checksum, name = line.split("  ",1)
            require(name in missing, f"Repeated or unknown entry {name}")
            missing.remove(name)
            require(sha256((ROOT/name).read_bytes()).hexdigest() == checksum, f"Bad hash {name}")
        require(not missing, f"Missing manifest entries {missing}")
        print("Complete package hashes and both embedded archives verified.")
    print("Manuscript input files and references verified.")
    return digests


def run(name, checks):
    print("\nRunning", name, flush=True)
    cmd = [sys.executable, "-B", "-I", "-S", "-X", "utf8", "-u", str(ROOT/name)]
    if name == "a2_moment_verify_all.py":
        cmd.append("--with-base")
    else:
        cmd.insert(1, "-O")
    output = []
    with subprocess.Popen(cmd, text=True, encoding="utf8", stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT) as proc:
        for line in proc.stdout:
            print(line, end="", flush=True)
            output.append(line)
    body = "".join(output).rstrip()
    require(proc.returncode == 0 and body.endswith(checks[0]), f"Failed to finish {name}")
    for token in checks[1:]:
        require(token in body, f"Did not find {token} in {name} output")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="include the base and companion papers")
    args = parser.parse_args()
    require(sys.version_info >= (3,10), "Use Python 3.10 or newer")
    print("Pair moments on line graphs")
    print(platform.python_implementation(), platform.python_version(), platform.system())
    original = integrity()
    for name, tokens in CHECKS.items():
        run(name,tokens)
    for name, value in original.items():
        require(sha256((ROOT/name).read_bytes()).hexdigest() == value, f"Changed file {name}")
    print("LINE_NOTE_CHECKS_PASSED", flush=True)
    if args.all:
        upstream()
        run("a2_moment_verify_all.py", ("MOMENT_CHECKS_PASSED", "ALL_CHECKS_PASSED",
            "BASE_ARCHIVE_REPLAY_PASSED "+next(iter(ARCHIVES.values())), "620300", "732134",
            "649909", "MOMENT_THRESHOLD_CHECKS_PASSED"))
        print("ALL_THREE_CHECKS_PASSED")


if __name__ == "__main__":
    main()
