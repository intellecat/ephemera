#!/usr/bin/env python3
"""Run the examples of the documentation as written.

    doc_examples.py LANG WORKDIR COMMAND...
    doc_examples.py check LANG OUTPUT       for swift and kotlin, see below

LANG is js, python, swift, kotlin or c.  A fenced block is an example if it is
a complete program: it starts with an import (or #include).  Blocks that use
Swiss Ephemeris or a bundler are skipped.  js, python and c programs run one by one; for
swift and kotlin all of them go into one program, WORKDIR/main.swift or
WORKDIR/Main.kt, since compiling is slow.  COMMAND runs with {file} and
{exe} replaced; without a COMMAND only the files are written.  In docs/recipes.md the text
block of each section is the output its examples must print; for swift and
kotlin, `check` compares the combined program's output.  The environment variable DOCS
gives other files to read (the site branch uses it for its own pages)."""
import glob
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOCS = os.environ.get("DOCS", "README.md docs/*.md docs/llms.txt bindings/*/README.md").split()
FENCE = {"js": "js|javascript|ts", "python": "python|py", "swift": "swift", "kotlin": "kotlin", "c": "c"}
EXT = {"js": "mjs", "python": "py", "swift": "swift", "kotlin": "kt", "c": "c"}


def examples(lang):
    for pattern in DOCS:
        for path in sorted(glob.glob(os.path.join(ROOT, pattern))):
            text = open(path, encoding="utf-8").read()
            for m in re.finditer(r"^```(?:%s)\n(.*?)^```" % FENCE[lang], text, re.S | re.M):
                code = m.group(1)
                if not re.match(r"\s*(?://.*\n|#(?!include).*\n|\s)*(import |from |#include)", code):
                    continue
                if lang == "c" and "int main" not in code or re.search(r"swisseph|\?url'|from '[^']*\.bin'", code.replace("Swiss Ephemeris", "")):
                    continue
                yield "%s:%d" % (os.path.relpath(path, ROOT), text[:m.start()].count("\n") + 2), code


def expected(where):
    """The output shown in the example's section of docs/recipes.md, or None."""
    path, line = where.rsplit(":", 1)
    if os.path.basename(path) != "recipes.md":
        return None
    before = "\n".join(open(os.path.join(ROOT, path), encoding="utf-8").read().split("\n")[:int(line)])
    m = re.search(r"^```text\n(.*?)\n```", before[before.rindex("\n## "):], re.S | re.M)
    return m.group(1) if m else None


def differs(where, output):
    want = expected(where)
    if want is None or want.strip() == output.strip():
        return ""
    return "FAIL %s prints\n%s\nbut the page shows\n%s" % (where, output.strip(), want)


def check(lang, path):
    parts = re.split(r"^((?:docs|bindings|README)\S*:\d+)\n", open(path, encoding="utf-8").read(), flags=re.M)[1:]
    outputs = dict(zip(parts[::2], parts[1::2]))
    wrong = [differs(w, outputs.get(w, "nothing")) for w, _ in examples(lang)]
    print("\n".join(x for x in wrong if x) or "All %d %s examples run, with the output shown." % (len(wrong), lang))
    sys.exit(any(wrong))


def combined(lang, items):
    """All swift or kotlin examples as one program: imports, then a function each."""
    imports, body, calls = [], [], []
    for i, (where, code) in enumerate(items):
        lines = code.split("\n")
        imports += [x for x in lines if x.startswith("import ") and x not in imports]
        rest = "\n".join("    " + x for x in lines if not x.startswith("import "))
        body.append(("func example%d() {\n%s\n}" if lang == "swift" else "fun example%d() {\n%s\n}") % (i, rest))
        calls.append('print("%s"); example%d()' % (where, i) if lang == "swift" else 'println("%s"); example%d()' % (where, i))
    main = "\n".join(calls) if lang == "swift" else "fun main() {\n%s\n}" % "\n".join("    " + c for c in calls)
    return "\n\n".join(["\n".join(imports)] + body + [main]) + "\n"


def main():
    if sys.argv[1] == "check":
        check(sys.argv[2], sys.argv[3])
    lang, work, command = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3:]
    os.makedirs(work, exist_ok=True)
    items = list(examples(lang))
    if not items:
        sys.exit("no %s examples found" % lang)
    if lang in ("swift", "kotlin"):
        open(os.path.join(work, "main.swift" if lang == "swift" else "Main.kt"), "w").write(combined(lang, items))
        print("%d %s examples written" % (len(items), lang))
        return
    failed = 0
    for i, (where, code) in enumerate(items):
        name = os.path.join(work, "example%d.%s" % (i, EXT[lang]))
        open(name, "w", encoding="utf-8").write(code)
        cmd = [c.replace("{file}", name).replace("{exe}", name + ".out") for c in command]
        r = subprocess.run(" ".join(cmd), shell=True, cwd=work, capture_output=True, text=True, timeout=300)
        if r.returncode:
            failed += 1
            print("FAIL %s (%s)\n%s" % (where, lang, (r.stderr or r.stdout)[-1500:]))
        elif differs(where, r.stdout):
            failed += 1
            print(differs(where, r.stdout))
        else:
            print("ok   %s" % where)
    if failed:
        sys.exit("%d of %d %s examples failed" % (failed, len(items), lang))
    print("All %d %s examples run." % (len(items), lang))


if __name__ == "__main__":
    main()
