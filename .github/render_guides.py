"""Build GitHub reading copies of the checksum-protected Markdown sources."""

import argparse
from pathlib import Path
import re

SOURCE = Path(__file__).resolve().parents[1] / "proofs"
OUTPUT = SOURCE / "guide"
NAMES = {
    "A2_FOUR_THIRDS_README.md": "cluster-lp.md",
    "a2_prefix_four_thirds.md": "cluster-lp.zh-CN.md",
    "A2_MOMENTS_README.md": "pair-moments.md",
    "a2_moment_extension.md": "pair-moments.zh-CN.md",
    "A2_PROOFS_README.md": "three-papers.zh-CN.md",
    "a2_prefix_optimization.md": "reduction.md",
    "a2_prefix_certificate.md": "certificate.md",
    "a2_optex_certificate.md": "alternative-mesh.md",
    "a2_gapexp_constructive.md": "rounding.md",
    "a2_weighted_cover.md": "weighted-rounding.md",
    "a2_signedmaj_one_negative.md": "negative-pairs.md",
    "a2_gapexp_multi.md": "two-or-three-negatives.md",
    "a2_majority_cliques.md": "clique-covers.md",
}


def link(match):
    name = match.group(1)
    if name.startswith(("https://", "http://", "#")):
        return match.group()
    return "](" + NAMES.get(name, "../" + name) + ")"


def inline(match):
    # A Chinese punctuation mark before a dollar sign can suppress inline math.
    start = match.start()
    prefix = " " if start and ord(match.string[start - 1]) > 127 else ""
    # GitHub disallows operatorname in the inverse hyperbolic tangent formula.
    formula = match.group(1).replace(r"\operatorname{arctanh}", r"\mathrm{arctanh}")
    return prefix + "$`" + formula + "`$"


def display(match):
    # GitHub leaves fences inside list items as code. At top level it treats
    # a TeX line break at the end of a Markdown line as a hard break as well.
    formula = re.sub(r"(?<=\\\\)\n[ ]*", " ", match.group(1))
    # Prevent an inequality such as i<j from being parsed as an HTML tag.
    formula = re.sub(r"<(?=[a-zA-Z])", "< ", formula)
    return "\n```math\n" + formula.strip() + "\n```\n"


def render(name):
    text = (SOURCE / name).read_text(encoding="utf-8")
    text = re.sub(r"\]\(([^)]+)\)", link, text)
    text = text.replace("from the directory containing this file", "from the extracted directory")
    text = text.replace("Run at the project root", "Run in `proofs/` or in the extracted supplement")
    text = text.replace("From the project directory,", "From `proofs/` or the extracted supplement,")
    text = text.replace("Run from this directory", "Run from `proofs/` or the extracted supplement")
    text = text.replace("在本目录", "在 `proofs/` 目录")
    text = text.replace("在本文件所在目录", "在解压目录")
    # Two sources use dollars already. The others use TeX delimiters and may
    # contain PowerShell variables, which need to retain their dollar signs.
    if "$$" in text:
        text = re.sub(r"\$([^$\n]+)\$", inline, text)
        text = re.sub(r"(?ms)^\$\$\n(.*?)^\$\$$", display, text)
    else:
        text = re.sub(r"\\\((.*?)\\\)", inline, text)
        text = re.sub(r"(?ms)^ *\\\[\n(.*?)^ *\\\]$", display, text)
    text = re.sub(r"\n{3,}", "\n\n", text)
    title, body = text.split("\n", 1)
    if NAMES[name].endswith(".zh-CN.md"):
        nav = f"[中文首页](../../README.zh-CN.md) · [复核目录](../README.md) · [原文](../{name})"
    else:
        nav = f"[Overview](../../README.md) · [Proof index](../README.md) · [Original](../{name})"
    return f"{title}\n\n{nav}\n{body.rstrip()}\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare without writing")
    args = parser.parse_args()
    if not args.check:
        OUTPUT.mkdir(exist_ok=True)
    for src, dest in NAMES.items():
        expected = render(src).encode("utf-8")
        target = OUTPUT / dest
        if args.check:
            if not target.exists() or target.read_bytes() != expected:
                raise SystemExit(f"Run python .github/render_guides.py to refresh {dest}")
        else:
            target.write_bytes(expected)
    print(f"{len(NAMES)} GitHub reading copies checked." if args.check
          else f"Wrote {len(NAMES)} GitHub reading copies.")
