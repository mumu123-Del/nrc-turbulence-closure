import { boolean, doublePrecision, pgTable, serial, text, timestamp } from "drizzle-orm/pg-core";

export const checks = pgTable("checks", {
  id: serial("id").primaryKey(),
  preset: text("preset").notNull(),
  amplitude: doublePrecision("amplitude").notNull(),
  frequency: doublePrecision("frequency").notNull(),
  viscosity: doublePrecision("viscosity").notNull(),
  critNorm: doublePrecision("crit_norm").notNull(),
  covered: boolean("covered").notNull(),
  createdAt: timestamp("created_at", { withTimezone: true }).notNull().defaultNow(),
});
