"""Reproduce the four-thirds certificate and its independent checks.

Run with Python >=3.10, e.g. python -I -S a2_prefix_verify_all.py.
All subprocesses use the active interpreter and only its standard library.
The proof checkers are independent of this driver and the reference log.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import platform
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
MESH = "a1_search_results/a2_prefix_mesh.json"
TREE = "a1_search_results/a2_prefix_tree.json"
PAPER = "a2_four_thirds_paper/"
MANUSCRIPT = ("four_thirds", "introduction", "budget", "reduction", "parameters",
              "certificate", "uniform", "algorithm", "lower", "finite", "reproduction",
              "probability", "rate", "weighted")
PROGRAMS = (
    "a2_prefix_verify_all.py", "a2_prefix_certificate.py", "a2_prefix_domain.py",
    "a2_prefix_polys.py", "a2_prefix_bernstein.py", "a2_prefix_replay.py",
    "a2_prefix_consistency.py", "a2_prefix_manuscript_check.py",
    "a2_optex_positive.py", "a2_optex_crosscheck.py",
    "a2_signedmaj_one_negative.py", "a2_signedmaj_several_negative.py",
    "a2_gapexp_multi.py", "a2_gapexp_constructive.py", "a2_gapexp_constructive_test.py",
    "a2_probability_round.py", "a2_probability_test.py", "a2_majority_audit.py",
    "a2_prefix_margin_check.py", "a2_weighted_round.py", "a2_weighted_test.py",
    "a2_weighted_survivors.py", "a2_weighted_survivors_test.py",
)
DATA = (MESH, TREE, "a1_search_results/a2_majority_tree.json") + tuple(
    PAPER + name + ".tex" for name in MANUSCRIPT
)


def require(condition, reason):
    if not condition:
        raise RuntimeError(reason)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_constants():
    """Check the strict inequalities used for the finite-instance margin."""
    h, beta = Q(131,100)**2, Q(131,100)**3
    theta, threshold, eps = Q(3,500), Q(1,1000), Q(1,10**9)
    saving = Q(1,500000)
    require(theta / h**2 > Q(203,100000), "prefix margin")
    require(theta / h**2 * threshold - 2*eps > saving, "large defect")
    require(1/beta < Q(45,100), "convex weight")
    d = Q(1,21)
    require((Q(1,2)-d)*d**2 > threshold, "hard threshold")
    require(3*(Q(1,2)-d)-3*threshold > 1, "three events in one row")
    kappa = 2*(Q(1,2)-d)/(Q(3,2)-d)
    require(kappa == Q(2,3)-Q(8,183) and kappa-Q(3,5) > Q(1,45),
            "saving in a split graph")
    gap = Q(55,100)*(1-32*threshold)/45 - Q(4,3)*threshold
    require(gap > Q(104,10000) and gap-eps > Q(1,100), "small defect")
    require(Q(1,100)-Q(7,3)*Q(64,15)*threshold > saving, "mixed signs")
    print("Uniform additive margin and probability-cost constants verified.")


def integrity():
    hashes = {}
    for name in sorted(PROGRAMS + DATA):
        hashes[name] = digest(ROOT / name)
        print(hashes[name], " ", name, sep="")
    manifest = ROOT / "SHA256SUMS"
    if manifest.exists():
        seen = set()
        for entry in manifest.read_text(encoding="ascii").splitlines():
            expected, name = entry.split("  ", 1)
            path = (ROOT / name).resolve()
            require(ROOT in path.parents and name not in seen, f"Invalid manifest entry {name}")
            require(digest(path) == expected, f"SHA-256 mismatch for {name}")
            seen.add(name)
        require(set(hashes) <= seen, "Incomplete manifest")
        print(f"All {len(seen)} entries in SHA256SUMS verified.")
    return hashes


def run(filename, *args, expect=(), isolated=True, optimized=False, alternate=False):
    print("\nRunning", filename, flush=True)
    opts = ["-B", "-I" if isolated else "-E", "-S", "-X", "utf8"]
    if optimized:
        opts.append("-O")
    command = [sys.executable, *opts, filename, *args]
    proc = subprocess.run(command, cwd=ROOT, text=True, encoding="utf-8",
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = proc.stdout
    if alternate and proc.returncode == 0:
        # Parse the degree and number of leaves in each of the 598 tests.
        rows = re.findall(r" degree (\d+) leaves (\d+) depth (\d+) seconds ", out)
        degrees = Counter()
        for d, count, depth in rows:
            degrees[int(d)] += int(count)
        positions = sum(count * comb(d+3, 3) for d, count in degrees.items())
        tets = sum(map(int, re.findall(r"^tetrahedra (\d+) ", out, re.M)))
        signs = re.findall(r"^signs (.*)$", out, re.M)
        print("\n".join(line for line in out.splitlines()
                        if line.startswith(("signs ", "leaves "))))
        print("Alternate triangulation:", tets, "tetrahedra,", len(rows), "tests,",
              sum(degrees.values()), "leaves,", positions, "coefficient positions.")
        require(len(set(signs)) == 8 and tets == 299 and len(rows) == 598
                and degrees == {13: 2, 15: 4, 16: 485, 17: 154}
                and max(int(d) for _, _, d in rows) == 7 and positions == 649909,
                "Unexpected alternate triangulation")
    else:
        print(out, end="" if out.endswith("\n") else "\n")
    require(proc.returncode == 0, f"{filename} failed with status {proc.returncode}")
    for token in expect:
        require(token in out, f"{filename} did not report {token!r}")


def main():
    require(sys.version_info >= (3, 10), "Please use Python 3.10 or newer")
    print("Four-thirds certificate verification")
    print(platform.python_implementation(), platform.python_version(), platform.system())
    hashes = integrity()
    check_constants()
    run("a2_prefix_margin_check.py", expect=("FINITE_RATE_CHECKS_PASSED",))
    run("a2_prefix_replay.py", optimized=True,
        expect=("Independent certificate verified", "'coefficients': 732134", "'zeros': 1611"))
    with TemporaryDirectory(prefix="four-thirds-") as temp:
        mesh, tree = Path(temp)/"mesh.json", Path(temp)/"tree.json"
        run("a2_prefix_certificate.py", "--mesh", mesh, "--tree", tree, optimized=True,
            expect=("Verified 867 leaves, 620300 nonnegative coefficients, including 1555 zeros.",))
        for fresh, name in ((mesh, MESH), (tree, TREE)):
            require(json.loads(fresh.read_bytes()) == json.loads((ROOT/name).read_bytes()),
                    f"Rebuilt data differ from {name}")
            print("Rebuilt JSON agrees with", name)
    run("a2_prefix_bernstein.py", optimized=True, expect=("subdivision checks passed",))
    run("a2_prefix_consistency.py", optimized=True,
        expect=("Six invalid witnesses rejected", "All normalized arrays agree exactly",
                "'roots': 794", "'leaves': 867", "'coefficients': 732134"))
    run("a2_prefix_manuscript_check.py", "--mesh", MESH, optimized=True,
        expect=("78 cells 272 tetrahedra", "All JSON vertices and trees agree",
                "Verified both coefficient counts"))
    # The subsequent programs include assertions. Never give them -O.
    run("a2_optex_positive.py", "all", alternate=True)
    run("a2_optex_crosscheck.py", isolated=False,
        expect=("All exact polynomial comparisons passed: 4186",))
    run("a2_signedmaj_one_negative.py", expect=("coefficients=397664",))
    run("a2_signedmaj_several_negative.py", isolated=False,
        expect=("coefficients=137904", "coefficients=34272"))
    run("a2_gapexp_multi.py", expect=("98838", "15504"))
    run("a2_gapexp_constructive_test.py", expect=("complete rounds 9032", "perturbed rounds 168",
        "direct residual rounds 160", "split checks 326 line graph rounds 3",
        "row identities with small denominators 48",
        "long rational round trips 2"))
    run("a2_probability_test.py", expect=("ordered triples 64 strict artificial diagonals 12",
        "direct residual rounds 80", "exhaustive rounds 2017"))
    run("a2_weighted_test.py", expect=("exhaustive weighted rounds 4034",
        "extreme and rescaled rounds 8", "random weighted rounds 120",
        "transfer checks 100", "capped line graph costs [3, 15, 35, 65]"))
    run("a2_weighted_survivors_test.py", expect=("conditional charges 576 individual draw checks 3456",
        "half-grid terminal checks 4170", "fixed-core threshold checks 511",
        "survivor winner 8 vertices 1 draws 7 triples cost 135",
        "survivor winner 9 vertices 0 draws 0 triples cost 156"))
    print("\nSupplementary clique-only result (independent of the main theorem)")
    run("a2_majority_audit.py", expect=("negative pairs 1", "negative pairs 0"))
    for name, checksum in hashes.items():
        require(digest(ROOT/name) == checksum, f"File changed during verification: {name}")
    print("\nALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
