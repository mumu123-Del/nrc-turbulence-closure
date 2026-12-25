import { sql } from "drizzle-orm";
import { db } from "@/db";

let ready: Promise<void> | null = null;

async function create() {
  // Same definitions as schema.ts, so a fresh database works without a manual push.
  await db.execute(sql`CREATE TABLE IF NOT EXISTS station_scores (
    split text NOT NULL, method text NOT NULL, lead integer NOT NULL, crps double precision NOT NULL,
    rmse double precision NOT NULL, spread_skill double precision NOT NULL,
    CONSTRAINT station_scores_split_method_lead_pk PRIMARY KEY (split, method, lead))`);
  await db.execute(sql`CREATE TABLE IF NOT EXISTS inference_runs (
    id serial PRIMARY KEY, station text NOT NULL, init text NOT NULL, lead integer NOT NULL,
    radius_km integer NOT NULL, crps_raw double precision NOT NULL, crps_static double precision NOT NULL,
    crps_da double precision NOT NULL, explained double precision NOT NULL,
    created_at timestamp DEFAULT now() NOT NULL)`);
}

export function ensureSchema() {
  ready ??= create().catch((error) => {
    ready = null;
    throw error;
  });
  return ready;
}
