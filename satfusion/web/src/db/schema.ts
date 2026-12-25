import { integer, jsonb, pgTable, serial, text, timestamp } from "drizzle-orm/pg-core";

export const savedViews = pgTable("saved_views", {
  id: serial("id").primaryKey(),
  name: text("name").notNull(),
  config: jsonb("config").notNull(),
  createdAt: timestamp("created_at", { withTimezone: true }).notNull().defaultNow(),
});

export const apiCache = pgTable("api_cache", {
  key: text("key").primaryKey(),
  body: text("body").notNull(),
  status: integer("status").notNull().default(200),
  fetchedAt: timestamp("fetched_at", { withTimezone: true }).notNull().defaultNow(),
});
