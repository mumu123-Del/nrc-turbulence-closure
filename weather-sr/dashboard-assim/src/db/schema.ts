import { doublePrecision, integer, pgTable, primaryKey, serial, text, timestamp } from "drizzle-orm/pg-core";

export const scores = pgTable(
  "station_scores",
  {
    split: text("split").notNull(),
    method: text("method").notNull(),
    lead: integer("lead").notNull(),
    crps: doublePrecision("crps").notNull(),
    rmse: doublePrecision("rmse").notNull(),
    spreadSkill: doublePrecision("spread_skill").notNull(),
  },
  (t) => [primaryKey({ columns: [t.split, t.method, t.lead] })],
);

export const inferenceRuns = pgTable("inference_runs", {
  id: serial("id").primaryKey(),
  station: text("station").notNull(),
  init: text("init").notNull(),
  lead: integer("lead").notNull(),
  radiusKm: integer("radius_km").notNull(),
  crpsRaw: doublePrecision("crps_raw").notNull(),
  crpsStatic: doublePrecision("crps_static").notNull(),
  crpsDa: doublePrecision("crps_da").notNull(),
  explained: doublePrecision("explained").notNull(),
  createdAt: timestamp("created_at").defaultNow().notNull(),
});
