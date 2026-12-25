export type Score = { crps: number; mae: number; cover80: number; full_minus_this_ci?: [number, number] };
export type Group1 = Record<string, Score> & { n: number };
export type Group2 = Record<string, Score> & { n: number; ci: Record<string, [number, number]> };
export type Track = "known" | "unseen";

export type Results = {
  r1: { n_inits: Record<string, number>; tracks: Record<Track, { n: number; groups: Record<string, Group1> }> };
  r2: {
    selected: string;
    correction: number[];
    val_crps: Record<string, number>;
    tracks: Record<Track, Record<string, Group2>>;
  };
  dsd: {
    all16: DsdScore;
    ir103: DsdScore;
    auc_difference_ci: [number, number];
  } | null;
};

export type DsdScore = {
  auc: number;
  n: number;
  Dm_mm: { mae: number; mae_climatology: number; n_test: number };
  log10Nw: { mae: number; mae_climatology: number; n_test: number };
};
