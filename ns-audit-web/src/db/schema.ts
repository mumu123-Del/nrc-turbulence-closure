import { integer, pgTable, serial, text, timestamp } from "drizzle-orm/pg-core";

export const claims = pgTable("claims", {
  id: serial("id").primaryKey(),
  slug: text("slug").notNull().unique(),
  line: text("line").notNull(),
  title: text("title").notNull(),
  statement: text("statement").notNull(),
  status: text("status").notNull(),
  detail: text("detail").notNull(),
  source: text("source").notNull(),
  position: integer("position").notNull(),
});

export const reviews = pgTable("reviews", {
  id: serial("id").primaryKey(),
  claimId: integer("claim_id")
    .notNull()
    .references(() => claims.id, { onDelete: "cascade" }),
  reviewer: text("reviewer").notNull(),
  note: text("note").notNull(),
  createdAt: timestamp("created_at", { withTimezone: true }).notNull().defaultNow(),
});
