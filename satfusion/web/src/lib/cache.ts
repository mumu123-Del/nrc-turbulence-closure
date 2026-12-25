import { eq } from "drizzle-orm";
import { db } from "@/db";
import { ensureTables } from "@/db/ensure";
import { apiCache } from "@/db/schema";

/** Database-backed cache: fresh hit, else refetch, else stale copy. */
export async function cached(key: string, maxAgeMs: number, load: () => Promise<string>) {
  let old: { body: string; fetchedAt: Date } | undefined;
  try {
    await ensureTables();
    [old] = await db.select().from(apiCache).where(eq(apiCache.key, key));
  } catch {
    // the cache is optional
  }
  if (old && Date.now() - old.fetchedAt.getTime() < maxAgeMs) return { body: old.body, at: old.fetchedAt, stale: false };
  try {
    const body = await load();
    const at = new Date();
    await db
      .insert(apiCache)
      .values({ key, body, fetchedAt: at })
      .onConflictDoUpdate({ target: apiCache.key, set: { body, fetchedAt: at } })
      .catch(() => {});
    return { body, at, stale: false };
  } catch (e) {
    if (old) return { body: old.body, at: old.fetchedAt, stale: true };
    throw e;
  }
}
