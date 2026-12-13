"""Check the public downloads, then run the original verifier in proofs/."""

from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parent
PROOFS = ROOT / "proofs"
ARCHIVE = ROOT / "a2_line_moment_paper/a2_proofs.zip"
EXPECTED = "9e3461b696c1a1064de496da6bf539572bb7249a0e5107e857f9e8e5351c4cb7"


def check_downloads():
    if sha256(ARCHIVE.read_bytes()).hexdigest() != EXPECTED:
        raise ValueError("SHA-256 mismatch for a2_proofs.zip")
    with ZipFile(ARCHIVE) as package:
        for name in package.namelist():
            data = package.read(name)
            if (PROOFS / name).read_bytes() != data:
                raise ValueError(f"Archive mismatch for proofs/{name}")
            if name.endswith((".pdf", ".zip")) and (ROOT / name).read_bytes() != data:
                raise ValueError(f"Download mismatch for {name}")
        print(f"Verified the archive, {len(package.namelist())} entries and paper downloads.",
              flush=True)


if __name__ == "__main__":
    check_downloads()
    command = [sys.executable, "-I", "-S", "-B", "-X", "utf8",
               "a2_line_verify_all.py", *sys.argv[1:]]
    sys.exit(subprocess.call(command, cwd=PROOFS))
