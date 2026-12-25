import { boolean, index, integer, pgTable, primaryKey, real, serial, text, timestamp } from "drizzle-orm/pg-core";

export const stations = pgTable("stations", {
  idx: integer("idx").primaryKey(),
  code: text("code").notNull(),
  name: text("name").notNull(),
  region: text("region").notNull(),
  unseen: boolean("unseen").notNull(),
  lat: real("lat").notNull(),
  lon: real("lon").notNull(),
  crpsWn3: real("crps_wn3"),
  crpsOmni: real("crps_omni"),
});

export const forecasts = pgTable(
  "forecasts",
  {
    station: integer("station").notNull(),
    init: integer("init").notNull(),
    lead: integer("lead").notNull(),
    y: real("y").notNull(),
    wn3: real("wn3").array().notNull(),
    v1: real("v1").array().notNull(),
    omni2: real("omni2").array().notNull(),
  },
  (t) => [primaryKey({ columns: [t.station, t.init, t.lead] }), index("forecasts_station_lead").on(t.station, t.lead)],
);

export const verificationRuns = pgTable("verification_runs", {
  id: serial("id").primaryKey(),
  createdAt: timestamp("created_at", { withTimezone: true }).notNull().defaultNow(),
  n: integer("n").notNull(),
  crpsWn3: real("crps_wn3").notNull(),
  crpsV1: real("crps_v1").notNull(),
  crpsOmni2: real("crps_omni2").notNull(),
});
