#!/usr/bin/env python3
"""Write the file list of bindings/python/src/ephemera/_download.py: names,
years, sizes and SHA-256 of the DE440, DE441 and minor-planet files.

    make_download_list.py [DE441 folder]     (default build/de441, all 30 files)

Run it when a published data file changes, and point SOURCES there at the
release that has the new files."""
import hashlib
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TARGET = os.path.join(ROOT, "bindings/python/src/ephemera/_download.py")
DE441 = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "build/de441")


def entry(path, year0, year1):
    with open(path, "rb") as f:
        b = f.read()
    return (os.path.basename(path), year0, year1, len(b), hashlib.sha256(b).hexdigest())


def tables(folder):
    out = []
    for name in os.listdir(folder):
        if not name.endswith(".bin"):
            continue
        path = os.path.join(folder, name)
        with open(path, "rb") as f:
            m = re.search(rb"DE44\d table (-?\d+)-(-?\d+),", f.read(256))
        out.append(entry(path, int(m.group(1)), int(m.group(2))))
    return sorted(out, key=lambda e: e[1])


files = {"de440": tables(os.path.join(ROOT, "data/de440")), "de441": tables(DE441)}
for name in ("minor", "minor-1000"):
    files[name] = [entry(os.path.join(ROOT, "data/eph-%s.bin" % name), 1900, 2100)]
assert len(files["de440"]) == 12 and len(files["de441"]) == 30, "files are missing"
for a, b in zip(files["de440"], files["de440"][1:]):
    assert a[2] == b[1], (a, b)

text = "FILES = {\n"
for data, entries in files.items():
    text += '    "%s": [\n' % data
    for e in entries:
        text += '        ("%s", %d, %d, %d,\n         "%s"),\n' % e
    text += "    ],\n"
text += "}\n"
with open(TARGET, encoding="utf-8") as f:
    source = f.read()
source, n = re.subn(r"^FILES = \{\n.*?^\}\n", lambda m: text, source, flags=re.M | re.S)
assert n == 1
with open(TARGET, "w", encoding="utf-8") as f:
    f.write(source)
