# Stability policy

From 1.0.0, Ephemera follows [semantic versioning](https://semver.org).
This page says what 1.x keeps stable and what a 1.x release may change.
The C library, the data files and every binding (`@astrologer/ephemera`,
`@astrologer/ephemera-de440`, `@astrologer/ephemera-de441`, `pyephemera`, the
Swift package and the Android library) share the major and minor version.  A
patch release may be for some of them only: 1.3.1 was for npm and Python.

## C API and ABI

Within 1.x:

- No public function, type, constant or macro is removed or renamed, and no
  signature changes.  New functions and constants may be added.
- Enum constants (`EPH_SUN`, `EPH_HOUSES_PLACIDUS`, ...) keep their values.
  Parameters that take them are `int`.
- Result structs keep their size and the offset of every field.  New fields
  take the place of `reserved` slots at the end; `reserved` is always
  zero-filled.  `eph_position` and `eph_observer` never change.
- Return codes keep their meaning: 0 for success, -1 for bad arguments or
  missing data, and the positive codes documented per function.
- The header path (`ephemeris/ephemeris.h`), the library name
  (`libephemeris`), the WebAssembly modules (`ephemeris*.wasm`) and the data
  file names (`eph-*.bin`, `de440-YEAR.bin`) stay.

`eph_version()` and `eph_version_number()` give the version of the library
actually linked; `EPH_VERSION_*` give the version of the header.

## Binding APIs

The same rules apply to the JavaScript, Python, Swift and Kotlin APIs: no
function, parameter or result field is removed or renamed within 1.x.
Functions, optional parameters and result fields may be added, and enums
may gain cases in a minor release (1.2 added eight house systems): in
Swift and Kotlin, switch over them with a `default` (or `else`) branch.

## Data files

- A 1.x library reads every data file published up to its own release,
  and the files of 0.6 (container version 3).  A file published later may
  need a later 1.x library: the DE441 tables of 1.1 (table format 5) are
  read from 1.1 on, and `loadDe441` says so for an older core.
- A library rejects a file it cannot use: one with an unknown container
  version, a bad checksum, or no section it recognises.  Loading then fails
  (`eph_load_file` returns -1, `loadData` returns false); it never succeeds
  silently with no data.
- New kinds of data come as new files or new sections in a minor release.
  Existing files keep their contents within 1.x, except for corrections.

## Numeric results

Results are not frozen to the last digit.  A 1.x release may change them:

- **within each feature's documented accuracy** ([docs/accuracy.md](docs/accuracy.md)),
  for bug fixes and improved models;
- **when the ΔT and leap-second tables are refreshed** from new IERS data,
  which shifts UT-based results (one second of ΔT moves the Moon by about
  0.5″).

A change larger than the documented accuracy, or a change of convention or
default (what a search returns, which limb defines sunrise), comes only in a
major release or behind a new flag.  The exception is a result that
contradicts its own definition: that is a bug, and is fixed in a patch release
(1.2.2: sidereal searches that left the nutation in).  The changelog lists every change to
results with its size.

## Threads

Queries are thread-safe: any number of threads may compute positions,
houses, searches and eclipses at the same time.  Loading or unloading data
(`eph_load_*`, `eph_unload_data`, `eph_load_embedded`) must not overlap
with queries or with each other: load at start-up, then query.  A
WebAssembly instance is single-threaded; use one instance per worker.

## Platforms

Each release is tested on Linux (x86-64, ARM64), macOS, Windows and
WebAssembly, built for the iOS simulator, and built for Android (arm64-v8a,
armeabi-v7a, x86_64, x86), whose Kotlin layer is tested on the desktop JVM.
Minimum versions: a C99 / C++17 compiler, Python 3.9, Node 20.16, Swift 5.9 (iOS 13, macOS 10.15), Android 5.0 (API 21).
Raising a minimum version is not a breaking change, but is noted in the
changelog.

## Deprecation

Anything to be removed in 2.0 is first marked deprecated during 1.x, with a
note in the changelog and the replacement to use.
