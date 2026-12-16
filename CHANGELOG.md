# Changelog

All notable changes to Ephemera are documented here.

## 0.6.2

### Fixed

- **A NaN date no longer crashes the native library.** A NaN year (from a NaN
  date passed to any UT function, or `eph_delta_t(NaN)`) fell through the
  Delta-T table's range checks and read far outside the table: a segmentation
  fault in Python, Swift, Kotlin and C (0.6.1 and earlier; WebAssembly returned
  NaN).  NaN in now gives NaN out.
- `eph_calendar_date` and `eph_split_longitude` handle NaN, infinite and
  out-of-range input (year 0, month 0, day NaN; sign/degrees/minutes 0,
  seconds NaN) instead of an undefined integer conversion.
- `eph_rise_set_ut` / `eph_star_rise_set_ut` return -1 (bad arguments) for a
  NaN latitude, longitude or date instead of 1 (no event); the bindings return
  `null` / `None` / `nil` as before.

### Documentation

- Twilight: pass `EPH_RISE_DISC_CENTER | EPH_RISE_NO_REFRACTION` with
  `horizon_alt` -6/-12/-18 deg (header, JS typings and all bindings).  The
  default flags (upper limb + refraction) give dawn 1.5-3 minutes early, more
  at high latitudes.
- `@astrologer/ephemera-de440` declares `@astrologer/ephemera >= 0.6.0` as a
  peer dependency (its tables need the 0.6 loader).

## 0.6.0

### Behavior change

- **Local solar eclipse search skips wholly below-horizon eclipses by default.**
  `eph_solar_eclipse_local` (and `solarEclipseLocal` / `solar_eclipse_local` across
  all bindings) now skips eclipses where the Sun's upper limb remains below the
  refracted horizon for the entire eclipse. Note that Ephemera uses the Sun's
  **upper limb** (matching standard sunrise/sunset), whereas Swiss Ephemeris uses
  the lower limb, so Ephemera returns brief horizon-grazing eclipses that Swiss
  Ephemeris skips. Pass `EPH_ECLIPSE_INCLUDE_BELOW_HORIZON` to
  `eph_solar_eclipse_local_ex` (or `includeBelowHorizon: true` /
  `include_below_horizon=True`) to restore the 0.5 behavior that also returns
  wholly below-horizon eclipses.
- **Strict horizon clipping for central phases & hidden maximum.** When a local
  solar eclipse's totality or annularity occurs entirely below the refracted
  horizon (for example São Paulo, 1980-08-10), `second_contact` and
  `third_contact` are reported as `0` and `type` is downgraded to
  `EPH_ECLIPSE_PARTIAL` if partial phases are visible. `maximum`, `magnitude`,
  `obscuration`, `altitude`, and `azimuth` still describe the geometric instant
  of greatest eclipse even when `max_visible == 0`; callers wanting the maximum
  *visible* magnitude/obscuration should evaluate `eph_solar_eclipse_how`
  (`solarEclipseHow` / `solarEclipseHowUT`) at `sunrise` or `sunset`.

### Added

- **Pure-Chebyshev DE440 tables (~6–10× faster).** Replaced the hybrid
  VSOP87/ELP + residual DE440 tables in `data/de440/` with pure Chebyshev
  polynomials fitted directly to JPL DE440 (~488 KB per century, 5.3 MB for
  1550–2650, `0.002″` accuracy, zero VSOP87/ELP evaluation). A full chart drops
  to ~25 µs in C, and 200,000 Moon positions run in ~0.42 s in Node WebAssembly
  (down from ~4.1 s).
- **New npm package `@astrologer/ephemera-de440`.** Ships all 12 pure-Chebyshev
  DE440 tables (1550–2650) with async and sync helpers (`loadDe440`,
  `loadDe440Sync`, `readDe440`, `readDe440Sync`, `centuriesForRange`).
- **Synchronous WebAssembly constructors.** `fromWasmSync(bytes)` and
  `createEphemeraSync({ module, data })` in `@astrologer/ephemera` for synchronous
  Node/Deno/bundler initialization without top-level `await`.
- **Atmospheric refraction, horizontal coordinates, and rise/set/transit.**
  - `eph_refraction` (Sæmundsson 1986 with smooth below-horizon taper)
  - `eph_equatorial_to_horizontal`, `eph_horizontal_ut`, `eph_horizontal_tt`,
    `eph_star_horizontal_ut` (azimuth clockwise from north, geometric altitude,
    and apparent refracted altitude)
  - `eph_rise_set_ut`, `eph_star_rise_set_ut` (rise, set, upper/lower meridian
    transit, upper/center/lower disc limb, optional twilight `horizon_alt`,
    optional refraction toggle)
- **Eclipse upgrades.**
  - `saros_member` (1-based member index within the Saros series, solar and lunar,
    verified across NASA's Five Millennium Canon)
  - `core_diameter_km` on `eph_solar_eclipse` and `eph_solar_eclipse_where_ex`
    (umbra/antumbra diameter perpendicular to the shadow axis, matching Swiss
    Ephemeris)
  - `azimuth`, `sunrise`, `sunset`, `partial_visible`, and `max_visible` on
    `eph_local_solar_eclipse` (`azimuth` also on `eph_local_eclipse_state`)
  - UT-in / UT-out eclipse wrappers (`eph_solar_eclipse_next_ut`,
    `eph_solar_eclipse_where_ut`, `eph_solar_eclipse_how_ut`,
    `eph_solar_eclipse_local_ut`, `eph_lunar_eclipse_next_ut`)
- **Frame conveniences.** `eph_true_obliquity` and
  `eph_ecliptic_to_equatorial_speed` (analytical RA/Dec daily motion including
  obliquity rate).
- Full API parity across C, JavaScript/TypeScript, Python (`pyephemera`), Swift,
  and Kotlin/Java.

## 0.5.1

### Fixed

- **Relativistic solar light deflection inside the Sun's disc.** Smoothly tapers
  the gravitational deflection inside the solar disc (`eph::deflect_sun`),
  preventing ~1.5″–22″ position jumps and speed spikes during superior
  conjunctions behind the Sun (e.g., Jupiter 1949-01-01, Mars 1919-05-09,
  Mercury 2079-05-08).
