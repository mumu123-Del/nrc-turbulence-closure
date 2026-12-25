import { doublePrecision, integer, pgTable, serial, text, uniqueIndex } from "drizzle-orm/pg-core";

export const scores = pgTable(
  "scores",
  {
    id: serial("id").primaryKey(),
    run: text("run").notNull(),
    region: text("region").notNull(),
    method: text("method").notNull(),
    variable: text("variable").notNull(),
    rmse: doublePrecision("rmse").notNull(),
    crps: doublePrecision("crps").notNull(),
    conservationError: doublePrecision("conservation_error").notNull(),
    powerRatio: doublePrecision("power_ratio").notNull(),
    spreadSkill: doublePrecision("spread_skill"),
  },
  (t) => [uniqueIndex("scores_key").on(t.run, t.region, t.method, t.variable)],
);

/** Round 2: scores on real WeatherNext 2 (FGN) forecasts. */
export const forecastScores = pgTable(
  "forecast_scores",
  {
    id: serial("id").primaryKey(),
    run: text("run").notNull(),
    experiment: text("experiment").notNull(), // "calibration" | "chain"
    truth: text("truth").notNull(),
    region: text("region").notNull(),
    method: text("method").notNull(),
    lead: integer("lead").notNull(),
    variable: text("variable").notNull(),
    crps: doublePrecision("crps").notNull(),
    rmse: doublePrecision("rmse").notNull(),
    spreadSkill: doublePrecision("spread_skill").notNull(),
  },
  (t) => [uniqueIndex("forecast_scores_key").on(t.run, t.experiment, t.truth, t.region, t.method, t.lead, t.variable)],
);
