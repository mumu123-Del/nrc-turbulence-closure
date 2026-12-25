import { createHash } from "node:crypto";
import { eq } from "drizzle-orm";
import { db } from "@/db";
import { scores } from "@/db/schema";
import metrics from "@/data/metrics.json";

type MethodScore = {
  rmse: number[];
  crps: number[];
  conservation_max_error: number[];
  small_scale_power_ratio: number[];
  spread_skill?: number[];
};

const run = createHash("sha256").update(JSON.stringify(metrics)).digest("hex").slice(0, 16);

/** Loads the evaluation report into PostgreSQL once per report version, then reads it back. */
export async function getScores() {
  const existing = await db.select().from(scores).where(eq(scores.run, run));
  if (existing.length) return existing;
  const regions = metrics.regions as Record<string, Record<string, MethodScore>>;
  const rows = Object.entries(regions).flatMap(([region, methods]) =>
    Object.entries(methods).flatMap(([method, s]) =>
      metrics.variables.map((variable, i) => ({
        run,
        region,
        method,
        variable,
        rmse: s.rmse[i],
        crps: s.crps[i],
        conservationError: s.conservation_max_error[i],
        powerRatio: s.small_scale_power_ratio[i],
        spreadSkill: s.spread_skill?.[i] ?? null,
      })),
    ),
  );
  await db.insert(scores).values(rows).onConflictDoNothing();
  return db.select().from(scores).where(eq(scores.run, run));
}
