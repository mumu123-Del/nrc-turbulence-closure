import { doublePrecision, integer, pgTable, serial, text, timestamp } from "drizzle-orm/pg-core";

export const evaluations = pgTable("evaluations", {
  id: serial("id").primaryKey(),
  family: text("family").notNull(),
  seed: integer("seed").notNull(),
  ratio: doublePrecision("ratio").notNull(),
  viscosity: doublePrecision("viscosity").notNull(),
  bound: doublePrecision("bound"),
  peakWeighted: doublePrecision("peak_weighted"),
  nonlinearRatio: doublePrecision("nonlinear_ratio").notNull(),
  createdAt: timestamp("created_at", { withTimezone: true }).notNull().defaultNow(),
});
