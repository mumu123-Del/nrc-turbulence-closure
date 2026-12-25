import { readFile } from "node:fs/promises";
import path from "node:path";
import { sql } from "drizzle-orm";
import { db } from "@/db";
import { forecasts, stations } from "@/db/schema";

type Station = typeof stations.$inferInsert;
type Row = [number, number, number, number, number[], number[], number[]];

const read = async <T>(name: string) =>
  JSON.parse(await readFile(path.join(process.cwd(), "data", name), "utf8")) as T;

async function seed() {
  const st = await read<Station[]>("stations.json");
  const rows = await read<Row[]>("forecasts.json");
  await db.transaction(async (tx) => {
    await tx.execute(sql`select pg_advisory_xact_lock(424242)`);
    await tx.execute(sql`create table if not exists stations (
      idx integer primary key, code text not null, name text not null, region text not null,
      unseen boolean not null, lat real not null, lon real not null, crps_wn3 real, crps_omni real)`);
    await tx.execute(sql`create table if not exists forecasts (
      station integer not null, init integer not null, lead integer not null, y real not null,
      wn3 real[] not null, v1 real[] not null, omni2 real[] not null, primary key (station, init, lead))`);
    await tx.execute(sql`create index if not exists forecasts_station_lead on forecasts (station, lead)`);
    await tx.execute(sql`create table if not exists verification_runs (
      id serial primary key, created_at timestamptz not null default now(), n integer not null,
      crps_wn3 real not null, crps_v1 real not null, crps_omni2 real not null)`);
    const count = await tx.select({ n: sql<number>`count(*)::int` }).from(forecasts);
    if (count[0].n === rows.length) return;
    await tx.delete(forecasts);
    await tx.delete(stations);
    await tx.insert(stations).values(st);
    for (let i = 0; i < rows.length; i += 2000) {
      await tx.insert(forecasts).values(
        rows.slice(i, i + 2000).map(([station, init, lead, y, wn3, v1, omni2]) => ({
          station, init, lead, y, wn3, v1, omni2,
        })),
      );
    }
  });
}

let ready: Promise<void> | null = null;

/** Create tables and load the committed test-period forecasts once per process. */
export function ensureSeeded() {
  ready ??= seed().catch((e) => {
    ready = null;
    throw e;
  });
  return ready;
}
