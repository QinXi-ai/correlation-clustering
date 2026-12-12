"""Verify the companion paper's calculations and, optionally, the base certificate.

Python 3.10+ and its standard library suffice. The mathematical arguments
and external theorems are not replaced by these checks.
"""

import argparse
from hashlib import sha256
from pathlib import Path
import platform
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parent
PAPER = "a2_moment_paper/"
BASE = "a2_four_thirds_paper/four_thirds_supplement.zip"
BASE_DIGEST = "1af768daf14964f0f55fcabdd14264860d2b92cd982e272bbc2bdd3d85c07da8"
INPUTS = ("overview", "near", "peel", "bits", "repair", "optimization",
          "coupling", "lifts", "thresholds", "hierarchy", "product", "checks")
TEX = tuple(PAPER + name + ".tex" for name in ("moments", *INPUTS))
CHECKS = {
    "a2_moment_triangle_check.py": ("MOMENT_TRIANGLE_CHECKS_PASSED",
        "contact patterns 758", "'vector': 35", "'opposite': 28", "'unambiguous': 23"),
    "a2_moment_numeric.py": ("MOMENT_NUMERIC_CHECKS_PASSED",
        "2.02 * 10^-22", "near-case cost < 1.31 B", "49 test rounds",
        "3 vector triples", "Product ratio <= 4/3 - 2 * 10^-22"),
    "a2_moment_peel_check.py": ("MOMENT_PEEL_CHECKS_PASSED",
        "Farkas 180 bounded 21", "agreement / t 4", "instances 2198",
        "'admissible': 32854", "'graphs': 32898", "'peelable': 7334", "'residual': 32206"),
    "a2_moment_repair_check.py": ("MOMENT_REPAIR_CHECKS_PASSED",
        "'cases': 12288", "'used': 1824", "'shared': 96", "orders checked 294912"),
    "a2_moment_lifts_check.py": ("MOMENT_LIFTS_CHECKS_PASSED",
        "Boolean assignments 8", "K5 line graph partitions 115975 optimum 15"),
    "a2_moment_threshold_check.py": ("MOMENT_THRESHOLD_CHECKS_PASSED",
        "k=2..16", "Weighted projection models: 16", "degree-four ratio 108/107"),
}
FILES = (BASE, *TEX, PAPER + "moments.pdf", *CHECKS, "a2_moment_verify_all.py",
         "a2_moment_package.py", "a2_moment_extension.md", "A2_MOMENTS_README.md")
LOG = "a1_search_results/a2_moment_validation.txt"
MANIFEST = "MOMENTS_SHA256SUMS"


def require(condition, reason):
    if not condition:
        raise RuntimeError(reason)


def integrity():
    hashes = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sorted(FILES)}
    require(hashes[BASE] == BASE_DIGEST, "The base supplement has changed")
    for name, h in hashes.items():
        print(h, name)
    manifest = ROOT / MANIFEST
    if manifest.exists():
        expected = set(FILES) | {LOG}
        for entry in manifest.read_text(encoding="ascii").splitlines():
            h, name = entry.split("  ", 1)
            require(name in expected, f"Unexpected manifest entry {name}")
            expected.remove(name)
            require(h == sha256((ROOT/name).read_bytes()).hexdigest(),
                    f"SHA-256 mismatch for {name}")
        require(not expected, f"Missing manifest entries {expected}")
        print("All companion archive hashes verified.")
    texts = [(ROOT/name).read_text(encoding="utf-8") for name in TEX]
    require(tuple(re.findall(r"\\input\{([^}]*)\}", texts[0])) == INPUTS,
            "Manuscript input list disagrees with the driver")
    body = "\n".join(texts)
    labels = re.findall(r"\\label\{([^}]*)\}", body)
    references = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", body))
    require(len(set(labels)) == len(labels) and references <= set(labels),
            "Duplicate label or undefined internal reference")
    citations = {key for group in re.findall(r"\\cite(?:\[[^]]*\])?\{([^}]+)\}", body)
                 for key in group.split(",")}
    require(citations == set(re.findall(r"\\bibitem\{([^}]+)\}", body)),
            "Bibliography and citations disagree")
    require(all(name in texts[-1] for name in CHECKS),
            "The checks appendix does not list all the programs")
    print("Manuscript inputs, references, and check file names verified.")


def run(path, expected):
    print("\nRunning", path.name, flush=True)
    cmd = [sys.executable, "-B", "-I", "-S", "-X", "utf8", "-u", str(path)]
    lines = []
    with subprocess.Popen(cmd, encoding="utf-8", text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT) as proc:
        for line in proc.stdout:
            print(line, end="", flush=True)
            lines.append(line)
    output = "".join(lines)
    require(proc.returncode == 0 and output.rstrip().endswith(expected[0]),
            f"{path.name} did not finish successfully")
    for token in expected[1:]:
        require(token in output, f"Missing output from {path.name}: {token!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--with-base", action="store_true",
                        help="also run the full original verification from the nested archive")
    args = parser.parse_args()
    require(sys.version_info >= (3, 10), "Use Python 3.10 or newer")
    print("Pair moments verification")
    print(platform.python_implementation(), platform.python_version(), platform.system())
    integrity()
    for program, expected in CHECKS.items():
        run(ROOT / program, expected)
    print("\nThese are exact auxiliary calculations and finite regressions.")
    print("They do not implement the full graph-input algorithm.")
    if args.with_base:
        print("\nReplaying the separate base certificate from the pinned archive.", flush=True)
        with TemporaryDirectory(prefix="gap-check-") as tmp:
            with ZipFile(ROOT / BASE) as archive:
                require(len(archive.namelist()) == 55 and archive.testzip() is None,
                        "Invalid base archive")
                archive.extractall(tmp)
            run(Path(tmp)/"a2_prefix_verify_all.py",
                ("ALL_CHECKS_PASSED", "620300 nonnegative coefficients", "732134",
                 "649909 coefficient positions", "All normalized arrays agree exactly"))
        print("BASE_ARCHIVE_REPLAY_PASSED", BASE_DIGEST)
    print("MOMENT_CHECKS_PASSED")


if __name__ == "__main__":
    main()
