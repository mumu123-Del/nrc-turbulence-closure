import { sql } from "drizzle-orm";
import { db } from "@/db";

let ready: Promise<unknown> | null = null;

/** Create the two tables on first use so a fresh deployment works without a manual push. */
export function ensureTables() {
  ready ??= (async () => {
    await db.execute(sql`create table if not exists saved_views (
      id serial primary key, name text not null, config jsonb not null,
      created_at timestamptz not null default now())`);
    await db.execute(sql`create table if not exists api_cache (
      key text primary key, body text not null, status integer not null default 200,
      fetched_at timestamptz not null default now())`);
  })().catch((e) => {
    ready = null;
    throw e;
  });
  return ready;
}
