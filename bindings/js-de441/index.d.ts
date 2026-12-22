/** Start year of a file (astronomical: -3000 is 3001 BC). */
export type De441Start = -3000 | -2000 | -1000 | 0 | 1000 | 2650;

export declare const MILLENNIA: readonly De441Start[];

export interface De441LoadOptions {
  /** Start year inclusive, astronomical (default -3000, i.e. 3001 BC). */
  from?: number;
  /** End year exclusive (default 3000). */
  to?: number;
  /** Explicit list of file start years (overrides from/to). */
  millennia?: readonly De441Start[];
}

export interface EphemerisLoader {
  loadData(bytes: Uint8Array): boolean;
  version(): string;
}

/** The file start years covering [fromYear, toYear); 1550-2650 (DE440's) has none. */
export declare function millenniaForRange(fromYear?: number, toYear?: number): De441Start[];

/** Read one DE441 file as bytes (Node: disk, browser: fetch). */
export declare function readDe441(start: De441Start): Promise<Uint8Array>;

/** Synchronously read one DE441 file (Node >= 20.16 / 22.3 or Deno). */
export declare function readDe441Sync(start: De441Start): Uint8Array;

/** Load DE441 tables into an Ephemera instance (needs @astrologer/ephemera >= 1.1.0-rc.4). */
export declare function loadDe441(
  eph: EphemerisLoader,
  options?: De441LoadOptions,
): Promise<De441Start[]>;

/** Synchronously load DE441 tables (Node/Deno; needs @astrologer/ephemera >= 1.1.0-rc.4). */
export declare function loadDe441Sync(
  eph: EphemerisLoader,
  options?: De441LoadOptions,
): De441Start[];
