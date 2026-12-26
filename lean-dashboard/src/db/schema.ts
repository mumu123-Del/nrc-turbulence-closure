import { boolean, doublePrecision, integer, jsonb, pgTable, serial, text, timestamp } from "drizzle-orm/pg-core";

export const checks = pgTable("checks", {
  id: serial("id").primaryKey(),
  name: text("name").notNull(),
  nu: doublePrecision("nu").notNull(),
  modes: jsonb("modes").notNull(),
  critNorm: doublePrecision("crit_norm").notNull(),
  covered: boolean("covered").notNull(),
  createdAt: timestamp("created_at").defaultNow().notNull(),
});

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
