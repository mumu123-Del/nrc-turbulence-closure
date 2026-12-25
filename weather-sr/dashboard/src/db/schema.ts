import { doublePrecision, pgTable, serial, text, uniqueIndex } from "drizzle-orm/pg-core";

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
