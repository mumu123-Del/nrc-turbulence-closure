import { createHash } from "node:crypto";
import { eq } from "drizzle-orm";
import { db } from "@/db";
import { forecastScores } from "@/db/schema";
import chain from "@/data/chain.json";
import era5 from "@/data/fgn_era5.json";
import t0 from "@/data/fgn_t0.json";

type Summary = { crps: number[][]; rmse: number[][]; spread_skill: number[][] };

const run = createHash("sha256").update(JSON.stringify([t0, era5, chain])).digest("hex").slice(0, 16);

function rows(experiment: string, truth: string, region: string, methods: Record<string, Summary>) {
  return Object.entries(methods).flatMap(([method, s]) =>
    t0.leads.flatMap((lead, l) =>
      t0.variables.map((variable, v) => ({
        run,
        experiment,
        truth,
        region,
        method,
        lead,
        variable,
        crps: s.crps[l][v],
        rmse: s.rmse[l][v],
        spreadSkill: s.spread_skill[l][v],
      })),
    ),
  );
}

/** Loads the FGN experiments into PostgreSQL once per report version, then reads them back. */
export async function getForecastScores() {
  const existing = await db.select().from(forecastScores).where(eq(forecastScores.run, run));
  if (existing.length) return existing;
  const all = [
    ...[t0, era5].flatMap((report) =>
      Object.entries(report.regions).flatMap(([region, r]) =>
        rows("calibration", report.truth, region, r.methods as Record<string, Summary>),
      ),
    ),
    ...Object.entries(chain.truths).flatMap(([truth, regions]) =>
      Object.entries(regions).flatMap(([region, r]) => rows("chain", truth, region, r.methods as Record<string, Summary>)),
    ),
  ];
  for (let i = 0; i < all.length; i += 500) {
    await db.insert(forecastScores).values(all.slice(i, i + 500)).onConflictDoNothing();
  }
  return db.select().from(forecastScores).where(eq(forecastScores.run, run));
}
