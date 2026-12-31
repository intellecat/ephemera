"""The files behind ephemera.download(): their addresses, checksums and cache."""

from __future__ import annotations

import hashlib
import http.client
import os
import sys
import tempfile
import urllib.request
from typing import List, Optional

# Where each set is, tried in order.  The files do not change between
# releases, so the addresses stay at the release the checksums were taken from.
SOURCES = {
    "de440": ("https://cdn.jsdelivr.net/npm/@astrologer/ephemera-de440@1.3.0/data/",
              "https://raw.githubusercontent.com/intellecat/ephemera/1.3.0/data/de440/"),
    "de441": ("https://github.com/intellecat/ephemera/releases/download/1.3.0/",
              "https://cdn.jsdelivr.net/npm/@astrologer/ephemera-de441@1.3.0/data/"),  # 3000 BC - AD 3000
    "minor": ("https://cdn.jsdelivr.net/gh/intellecat/ephemera@1.3.0/data/",
              "https://raw.githubusercontent.com/intellecat/ephemera/1.3.0/data/"),
}
SOURCES["minor-1000"] = SOURCES["minor"]

# name, first year, end year, bytes, SHA-256 (written by tools/make_download_list.py).
FILES = {
    "de440": [
        ("de440-1550.bin", 1550, 1600, 248781,
         "bccdae4b509a4638ab32ca3f7dedd33f8b33d549d3d2320e32b0d86cbe96c435"),
        ("de440-1600.bin", 1600, 1700, 496437,
         "7e3a85dca037d6747648733715e68b82d16798c5e2ff8369cc7b347ea30c1fc0"),
        ("de440-1700.bin", 1700, 1800, 495813,
         "32c826e92dbd2447aea1122a0f02c7959c2b7d4b1cba9664ac27651662095753"),
        ("de440-1800.bin", 1800, 1900, 499560,
         "91edc55863a1bcdcdce50ba9a57f7eae8dc67c4d3c60739e401942c65c800602"),
        ("de440-1900.bin", 1900, 2000, 499739,
         "6ec0ed039864a4f83ba5f3cd00f2a4a930bf77eac395940d826c9c9342007b96"),
        ("de440-2000.bin", 2000, 2100, 499081,
         "7dba7d400529d0105128a85ef81ef08724217ed176261d94f047702b6d24c705"),
        ("de440-2100.bin", 2100, 2200, 499243,
         "b983d49e492ae6271d9bbb7dcc5e694075f279803a9a6858f2b5de7d7b7acf61"),
        ("de440-2200.bin", 2200, 2300, 499166,
         "99723562f7724f9c20110d1722ecf58fa6ca5f16d0b111820336cf48412e446f"),
        ("de440-2300.bin", 2300, 2400, 499310,
         "7889c7e09af049f71950eaa1fcb43b3bc36a89c9c1dc07b101325a76e1cbbce0"),
        ("de440-2400.bin", 2400, 2500, 499742,
         "4bbf62ec26e9854cbf871bcf404a808f75b0e5001404b905f1d609819be83a3b"),
        ("de440-2500.bin", 2500, 2600, 499484,
         "f471681bdb7d7aec19141be1d7118c526b485cb8c8dc0509e3385d0a5073458f"),
        ("de440-2600.bin", 2600, 2650, 248678,
         "b599d07a59c4f8bee52e6daa76094d2541aae5c0ab0531e045ba580a00ea8ce0"),
    ],
    "de441": [
        ("de441-m13000.bin", -13000, -12000, 3883965,
         "5447dd3da88fa2b15e6af645682fd2c393188a436a43ffc81ebb77b435acc9ba"),
        ("de441-m12000.bin", -12000, -11000, 3860110,
         "12530af354feb9f8b1c71431bc098f854ffb8a26943cec3b8f43a227dc36e24b"),
        ("de441-m11000.bin", -11000, -10000, 3843795,
         "9ba9bf433c358dd0644eec23292e3d5eb911f289dd7ea8d156606de886aa9ee7"),
        ("de441-m10000.bin", -10000, -9000, 3786670,
         "9fe4a9bdda22ffe685f1ece56307341eaf53d36cd136ad9fe28187b8c627596b"),
        ("de441-m9000.bin", -9000, -8000, 3749263,
         "1c8d7a8e98f20bb37c35873306fdb0cc55ff33986ae8bf43e5852817105f1d6c"),
        ("de441-m8000.bin", -8000, -7000, 3737491,
         "ee7302260ae311c7d63c801c024d05e78c1c8329b94da35339ca84a68c187ec3"),
        ("de441-m7000.bin", -7000, -6000, 3719256,
         "fa88e89103c7a429311939f91cdf0c8b7384e17a8370afb8cba24785e547a78f"),
        ("de441-m6000.bin", -6000, -5000, 3683809,
         "59dc26964417ad5fb4ada6cfdbcc2b8648ea21bcfe83f4b4c929c00386d0eae4"),
        ("de441-m5000.bin", -5000, -4000, 3656123,
         "985a5f4047a6548c08270283bd0f6f35c850d551ad36c5634b05476e363888eb"),
        ("de441-m4000.bin", -4000, -3000, 3634897,
         "99b4c52fd78474b350bc38469802183ebaf4dd9b902a688dae89c35afeb60e75"),
        ("de441-m3000.bin", -3000, -2000, 3644128,
         "71068696dfea1565b5914ac73c706262b32b60bb56183c2f3edc64167e64c3ee"),
        ("de441-m2000.bin", -2000, -1000, 3622190,
         "e20db7d5276f0e2c0f8554606aadfb0fb4f2739bc5c322eedefabcd6d5365a45"),
        ("de441-m1000.bin", -1000, 0, 3628120,
         "4155cfd40615e098fccd469ca7cfd6b3efda752da9529d7be3f6e60dfd14b219"),
        ("de441-0.bin", 0, 1000, 3609661,
         "30aa28ce07ae7abebecf904dbf2d971fe938d97a58c39b30bd9354c11ad9c052"),
        ("de441-1000.bin", 1000, 1550, 1956838,
         "592d0e922df56761a5808502e83ae0f13e3fa3d38e88be62653727758f7d1c14"),
        ("de441-2650.bin", 2650, 3000, 1233884,
         "81d461094c62738195e8906906645593d938c3d36210279cb0f190e11e0b8b27"),
        ("de441-3000.bin", 3000, 4000, 3600076,
         "bcba632f4b2c4dd3950461eecc3698d9ee4847f9c7ce23274609abe32a637e3c"),
        ("de441-4000.bin", 4000, 5000, 3604757,
         "bd7429f44de87c3e3b48cf87c83657fae9e9e0faf2acae7a9b8e7a36736f9ed6"),
        ("de441-5000.bin", 5000, 6000, 3585006,
         "1d83ab6be0f4535e1d1e429c1098380d03ccf0a71a459d676b10bfe2e4cc520a"),
        ("de441-6000.bin", 6000, 7000, 3592985,
         "273fd8bd55726794c66c6b4db7c6bacced6c59a9a2a0dbe239a1224cdb779a6f"),
        ("de441-7000.bin", 7000, 8000, 3599095,
         "a2e6d800a68f6f532e05e99f3d19749fd0cfa03599a0203d4851a5a413469ff2"),
        ("de441-8000.bin", 8000, 9000, 3619024,
         "83173d570115a6a053ceb2b4bec2fa0b5ab2cb1eb335860879832c9062deaceb"),
        ("de441-9000.bin", 9000, 10000, 3642252,
         "735a808131f3cede2a56070eaede62f469487912205185028e1e2d4093b464cc"),
        ("de441-10000.bin", 10000, 11000, 3674533,
         "51dbb119a5a038cd370a55e04b4435bfd071a023be829efb409d84cc1a5ecfac"),
        ("de441-11000.bin", 11000, 12000, 3659954,
         "cdb57af6abbeb144d9d8143cf32369d06ada5d7ac77afac3a3a4f402c45554e5"),
        ("de441-12000.bin", 12000, 13000, 3710961,
         "5e2a30a21114d3db6a6d3c48418369982497bbc9ef2ba219cf0d09cd191113aa"),
        ("de441-13000.bin", 13000, 14000, 3752202,
         "1d8eb79d853fd65390cbfd63ce98623dd2bde41eadb2862818e3aef2dbb127f9"),
        ("de441-14000.bin", 14000, 15000, 3820240,
         "a1a1468a2cd0abbaac40f8862cd69196cd6cc2821ef2b32add669ef32db999e7"),
        ("de441-15000.bin", 15000, 16000, 3881770,
         "4c849fb3e18701215f5d9ef9a3f52a926110bd3c536989fb457b3a49208cf5d2"),
        ("de441-16000.bin", 16000, 17000, 3952660,
         "6b3ad1fca6e845ed76211b092a97bac288f1d05c18a11b3c078c7ce2886e4bcc"),
    ],
    "minor": [
        ("eph-minor.bin", 1900, 2100, 5699464,
         "1e410add3f19f49b6b20d02c95b92c101d32973dcb69db2df6fc511244f724ab"),
    ],
    "minor-1000": [
        ("eph-minor-1000.bin", 1900, 2100, 17246192,
         "63f5c806cee362102215d096704d5d47a888e05b6e60c204f8705b7563e4faf3"),
    ],
}

TIMEOUT = 60  # seconds without an answer


def cache_folder(cache_dir=None) -> str:
    if cache_dir is not None:
        return os.fspath(cache_dir)
    if os.environ.get("EPHEMERA_CACHE"):
        return os.environ["EPHEMERA_CACHE"]
    if sys.platform == "win32":
        base = os.environ.get("LOCALAPPDATA") or os.path.expanduser(r"~\AppData\Local")
    elif sys.platform == "darwin":
        base = os.path.expanduser("~/Library/Caches")
    else:
        base = os.environ.get("XDG_CACHE_HOME") or os.path.expanduser("~/.cache")
    return os.path.join(base, "ephemera")


def select(data: str, from_year: Optional[int], to_year: Optional[int]) -> list:
    """The entries of FILES[data] covering from_year up to the start of to_year."""
    if data not in FILES:
        raise ValueError(f"unknown data {data!r}; available: {', '.join(FILES)}")
    entries = FILES[data]
    if not data.startswith("de44"):
        if from_year is not None or to_year is not None:
            raise ValueError(f"{data!r} is a single file for 1900-2100: leave the years out")
        return entries
    if data == "de441" and (from_year is None or to_year is None):
        raise ValueError("give from_year and to_year for 'de441': all its files are 107 MB")
    lo = entries[0][1] if from_year is None else from_year
    hi = entries[-1][2] if to_year is None else to_year
    if not lo < hi:
        raise ValueError(f"from_year ({lo}) must be before to_year ({hi})")
    chosen = [e for e in entries if e[2] > lo and e[1] < hi]
    if not chosen:
        raise ValueError(f"no {data!r} file covers {lo}-{hi}: "
                         "DE440 is 1550-2650, and DE441 -13000 to 17000 outside it")
    return chosen


def _good(path: str, size: int, sha256: str) -> bool:
    try:
        if os.path.getsize(path) != size:
            return False
        digest = hashlib.sha256()
        with open(path, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                digest.update(block)
        return digest.hexdigest() == sha256
    except FileNotFoundError:
        return False


def _fetch_one(url: str, path: str, size: int, sha256: str) -> None:
    """Download to a temporary file beside path, check it, then rename it, so
    that path is never incomplete, whatever other processes do."""
    fd, tmp = tempfile.mkstemp(prefix=os.path.basename(path) + ".", suffix=".part", dir=os.path.dirname(path))
    try:
        digest, got = hashlib.sha256(), 0
        request = urllib.request.Request(url, headers={"User-Agent": "pyephemera"})
        with os.fdopen(fd, "wb") as out, urllib.request.urlopen(request, timeout=TIMEOUT) as reply:
            while got <= size:
                block = reply.read(1 << 16)
                if not block:
                    break
                got += len(block)
                digest.update(block)
                out.write(block)
        if got != size or digest.hexdigest() != sha256:
            raise OSError("the file received is not the expected one (size or checksum)")
        os.chmod(tmp, 0o644)  # mkstemp makes it private
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def fetch(data: str, from_year: Optional[int] = None, to_year: Optional[int] = None, cache_dir=None) -> List[str]:
    entries = select(data, from_year, to_year)
    folder = os.path.abspath(cache_folder(cache_dir))
    os.makedirs(folder, exist_ok=True)
    paths = []
    for name, _, _, size, sha256 in entries:
        path = os.path.join(folder, name)
        if not _good(path, size, sha256):
            errors = []
            for base in SOURCES[data]:
                try:
                    _fetch_one(base + name, path, size, sha256)
                    break
                except (OSError, http.client.HTTPException) as e:  # OSError: urllib's errors and time-outs too
                    errors.append(f"{base + name}: {e}")
            else:
                raise OSError(f"cannot download {name}\n  " + "\n  ".join(errors))
        paths.append(path)
    return paths
