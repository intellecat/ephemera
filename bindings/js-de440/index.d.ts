export type De440Century =
  | 1550 | 1600 | 1700 | 1800 | 1900 | 2000 | 2100 | 2200 | 2300 | 2400 | 2500 | 2600;

export declare const CENTURIES: readonly De440Century[];

export interface De440LoadOptions {
  /** Start year inclusive (default 1550). */
  from?: number;
  /** End year exclusive (default 2650). */
  to?: number;
  /** Explicit list of century start years (overrides from/to). */
  centuries?: readonly De440Century[];
}

export interface EphemerisLoader {
  loadData(bytes: Uint8Array): boolean;
}

/** Return the century start years covering [fromYear, toYear). */
export declare function centuriesForRange(fromYear?: number, toYear?: number): De440Century[];

/** Read a single DE440 century file as bytes (Node: disk, browser: fetch). */
export declare function readDe440(century: De440Century): Promise<Uint8Array>;

/** Synchronously read a single DE440 century file (Node >= 20.16 / 22.3 or Deno). */
export declare function readDe440Sync(century: De440Century): Uint8Array;

/** Load DE440 century tables into an Ephemera instance. */
export declare function loadDe440(
  eph: EphemerisLoader,
  options?: De440LoadOptions,
): Promise<De440Century[]>;

/** Synchronously load DE440 century tables into an Ephemera instance (Node/Deno). */
export declare function loadDe440Sync(
  eph: EphemerisLoader,
  options?: De440LoadOptions,
): De440Century[];
