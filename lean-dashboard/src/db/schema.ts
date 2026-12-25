import { doublePrecision, integer, pgTable, serial, text, timestamp } from "drizzle-orm/pg-core";

export const checks = pgTable("ns_checks", {
  id: serial("id").primaryKey(),
  family: text("family").notNull(),
  seed: integer("seed").notNull(),
  amplitude: doublePrecision("amplitude").notNull(),
  viscosity: doublePrecision("viscosity").notNull(),
  modes: integer("modes").notNull(),
  criticalNorm: doublePrecision("critical_norm").notNull(),
  ratio: doublePrecision("ratio").notNull(),
  createdAt: timestamp("created_at").defaultNow().notNull(),
});
