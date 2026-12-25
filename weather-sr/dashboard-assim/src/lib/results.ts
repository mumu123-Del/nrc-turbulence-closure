import { asc, sql } from "drizzle-orm";
import { db } from "@/db";
import { ensureSchema } from "@/db/ensure";
import { scores } from "@/db/schema";
import assim from "@/data/assim.json";

export type Interval = [number, number, number];
export type Split = {
  scores: Record<string, Record<string, unknown>>;
  reductions: Record<string, Record<string, Interval>>;
  unseen_stations: number;
  median_nearest_km: number;
  samples: number;
};
export const splits = assim as unknown as Record<string, Split>;

let seeded: Promise<void> | null = null;

async function seed() {
  await ensureSchema();
  const rows = Object.entries(splits).flatMap(([split, s]) =>
    Object.entries(s.scores).flatMap(([method, byLead]) =>
      Object.entries(byLead)
        .filter(([lead]) => /^\d+$/.test(lead))
        .map(([lead, v]) => {
          const m = v as { crps: number; rmse: number; spread_skill: number };
          return { split, method, lead: Number(lead), crps: m.crps, rmse: m.rmse, spreadSkill: m.spread_skill };
        }),
    ),
  );
  await db
    .insert(scores)
    .values(rows)
    .onConflictDoUpdate({
      target: [scores.split, scores.method, scores.lead],
      set: { crps: sql`excluded.crps`, rmse: sql`excluded.rmse`, spreadSkill: sql`excluded.spread_skill` },
    });
}

export async function getScores() {
  seeded ??= seed().catch((error) => {
    seeded = null;
    throw error;
  });
  await seeded;
  return db.select().from(scores).orderBy(asc(scores.split), asc(scores.method), asc(scores.lead));
}
