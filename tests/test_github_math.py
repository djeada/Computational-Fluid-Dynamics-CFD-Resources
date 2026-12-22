"""Formulas that GitHub refuses to render, or shows as raw text."""

import re
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CODE = re.compile(r"^\s*```(?!math).*?^\s*```", re.S | re.M)
FENCE = re.compile(r"^\s*```math.*?^\s*```", re.S | re.M)
DISPLAY = re.compile(r"\$\$(.*?)\$\$", re.S)
SAFE = re.compile(r"\$?`[^`\n]*`\$?")
INLINE = re.compile(r"(?<![\\$])\$(?!\$)([^$\n]+?)(?<!\\)\$")
# Markdown removes this backslash. It leaves "\\\\" alone at the end of a line.
ESCAPE = re.compile(r"\\\\(?!\n)|(?<!\\)\\[!-/:-@\[\]^-`{-~]")


# A letter in front of $`, or $`...`$ in a link text, leaves the formula as raw text
GLUED = re.compile(r"[A-Za-z]\$`[^`\n]*`\$|\[[^\]\n]*\$`[^`\n]*`\$[^\]\n]*\]\(")


def problems(text):
    text = CODE.sub("", text)
    yield from GLUED.findall(FENCE.sub("", text))
    if "\\operatorname" in SAFE.sub(lambda m: m[0] if m[0][0] == "$" else "", text):
        yield "\\operatorname"
    text = SAFE.sub("", FENCE.sub("", text))
    yield from (f for f in DISPLAY.findall(text) if ESCAPE.search(f))
    for formula in INLINE.findall(DISPLAY.sub("", text)):
        if ESCAPE.search(formula) or formula != formula.strip():
            yield formula


class GithubMathTests(unittest.TestCase):
    def test_checker_finds_each_problem(self):
        for bad in (
            r"$\operatorname{Im} F$",
            r"$a\,b$",
            r"$p = $ x",
            r"MPa$`\sqrt{m}`$",
            r"[moments of $`f`$](a.md)",
            "$$\na \\\\ b\n$$",
        ):
            self.assertTrue(list(problems(bad)), bad)
        for good in (r"$`a\,b`$", "```math\na \\\\ b\n```", r"`\operatorname`"):
            self.assertEqual(list(problems(good)), [], good)

    def test_every_markdown_file(self):
        names = subprocess.check_output(["git", "ls-files", "*.md"], cwd=ROOT)
        for name in names.decode().splitlines():
            with self.subTest(name):
                found = list(problems((ROOT / name).read_text(encoding="utf-8")))
                self.assertEqual(found, [])


if __name__ == "__main__":
    unittest.main()
