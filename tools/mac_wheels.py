#!/usr/bin/env python3
"""The macOS wheels of the Python package, built on any machine with Zig.

    mac_wheels.py STAGED LINUX_WHEEL OUTDIR

STAGED is build/python (make python) or an unpacked sdist, LINUX_WHEEL any
wheel of the same version.  The package is pure Python around one plain
shared library loaded with ctypes, so a macOS wheel is the Linux one with the
library compiled for macOS and the tag changed.  Each library is checked
before it is packed: processor, oldest macOS, exported functions, signature,
and that it needs nothing but the system."""
import base64
import glob
import hashlib
import os
import re
import struct
import subprocess
import sys
import tempfile
import zipfile

# Zig target, wheel tag, Mach-O processor, oldest macOS.
TARGETS = [("aarch64-macos.11.0", "macosx_11_0_arm64", 0x0100000C, (11, 0)),
           ("x86_64-macos.10.13", "macosx_10_13_x86_64", 0x01000007, (10, 13))]
LIBRARY = "ephemera/libephemera_native.dylib"


def build(staged, target, out):
    c = os.path.join(staged, "csrc")
    with tempfile.TemporaryDirectory() as tmp:
        data = os.path.join(tmp, "embedded_data.cpp")
        subprocess.run(["cmake", "-DIN=" + os.path.join(c, "eph-1as-chiron.bin"), "-DOUT=" + data,
                        "-P", os.path.join(c, "tools", "embed.cmake")], check=True)
        sources = sorted(s for s in glob.glob(os.path.join(c, "src", "*.cpp")) if not s.endswith("embedded_none.cpp"))
        subprocess.run(["zig", "c++", "-target", target, "-O2", "-std=c++17", "-DNDEBUG", "-fPIC", "-shared", "-s",
                        "-I" + os.path.join(c, "include"), "-I" + os.path.join(c, "src"), "-I" + os.path.join(c, "data"),
                        *sources, data, os.path.join(c, "data", "delta_t_data.cpp"),
                        "-Wl,-install_name,@rpath/libephemera_native.dylib", "-o", out], check=True)


def check(path, cpu, oldest, header):
    b = open(path, "rb").read()
    magic, got_cpu, _, kind, commands = struct.unpack("<5I", b[:20])
    assert magic == 0xFEEDFACF and kind == 6, "not a 64-bit macOS library"
    assert got_cpu == cpu, "built for the wrong processor"
    needs, version, signed, symbols, o = [], None, False, set(), 32
    for _ in range(commands):
        cmd, size = struct.unpack("<2I", b[o:o + 8])
        if cmd == 0xC:  # LC_LOAD_DYLIB
            at = o + struct.unpack("<I", b[o + 8:o + 12])[0]
            needs.append(b[at:b.index(b"\0", at)].decode())
        elif cmd in (0x24, 0x32):  # LC_VERSION_MIN_MACOSX, LC_BUILD_VERSION
            v = struct.unpack("<I", b[o + (8 if cmd == 0x24 else 12):][:4])[0]
            version = (v >> 16, (v >> 8) & 255)
        elif cmd == 0x1D:  # LC_CODE_SIGNATURE
            signed = True
        elif cmd == 0x2:  # LC_SYMTAB
            symoff, nsyms, stroff, _ = struct.unpack("<4I", b[o + 8:o + 24])
            for i in range(nsyms):
                strx, typ, _, _, _ = struct.unpack("<IBBHQ", b[symoff + 16 * i:symoff + 16 * i + 16])
                if typ & 1 and typ & 0x0E:  # external and defined
                    at = stroff + strx
                    symbols.add(b[at:b.index(b"\0", at)].decode())
        o += size
    assert version == oldest, "needs macOS %s, not %s" % (version, oldest)
    assert all(n.startswith("/usr/lib/") for n in needs), "needs %s" % needs
    assert signed or cpu != 0x0100000C, "unsigned: Apple silicon would refuse to load it"
    api = set(re.findall(r"\b(eph_[a-z0-9_]+)\(", re.sub(r"/\*.*?\*/", "", open(header).read(), flags=re.S)))
    missing = sorted(f for f in api if "_" + f not in symbols)
    assert len(api) > 70 and not missing, "functions missing: %s" % missing
    return len(api), needs


def pack(linux_wheel, library, tag, outdir):
    src = zipfile.ZipFile(linux_wheel)
    name = "-".join(os.path.basename(linux_wheel).split("-")[:3] + ["none", tag]) + ".whl"
    files, record_name = [], None
    for info in src.infolist():
        n = info.filename
        if n.endswith("/") or n.endswith(".so"):
            continue
        if n.endswith(".dist-info/RECORD"):
            record_name = n
            continue
        data = src.read(n)
        if n.endswith(".dist-info/WHEEL"):
            lines = [x for x in data.decode().splitlines() if x and not x.startswith(("Tag:", "Generator:"))]
            data = "\n".join(lines[:1] + ["Generator: ephemera tools/mac_wheels.py"] + lines[1:] + ["Tag: py3-none-" + tag, ""]).encode()
        files.append((n, data, 0o644))
    files.append((LIBRARY, open(library, "rb").read(), 0o755))
    record = "".join("%s,sha256=%s,%d\n" % (n, base64.urlsafe_b64encode(hashlib.sha256(d).digest()).rstrip(b"=").decode(), len(d))
                     for n, d, _ in files) + record_name + ",,\n"
    path = os.path.join(outdir, name)
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for n, d, mode in files + [(record_name, record.encode(), 0o644)]:
            zi = zipfile.ZipInfo(n, (2020, 1, 1, 0, 0, 0))
            zi.external_attr, zi.compress_type = (0o100000 | mode) << 16, zipfile.ZIP_DEFLATED
            z.writestr(zi, d)
    return path


def main():
    staged, linux_wheel, outdir = sys.argv[1:4]
    assert "-py3-none-" in os.path.basename(linux_wheel), "expected a py3-none wheel"
    os.makedirs(outdir, exist_ok=True)
    header = os.path.join(staged, "csrc", "include", "ephemeris", "ephemeris.h")
    for target, tag, cpu, oldest in TARGETS:
        with tempfile.TemporaryDirectory() as tmp:
            lib = os.path.join(tmp, "libephemera_native.dylib")
            build(staged, target, lib)
            n, needs = check(lib, cpu, oldest, header)
            path = pack(linux_wheel, lib, tag, outdir)
        print("%s: %d functions, macOS %d.%d+, needs %s" % (os.path.basename(path), n, *oldest, ", ".join(needs)))


if __name__ == "__main__":
    main()
