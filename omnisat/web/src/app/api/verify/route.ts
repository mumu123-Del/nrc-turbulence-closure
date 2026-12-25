import { desc, sql } from "drizzle-orm";
import { db } from "@/db";
import { verificationRuns } from "@/db/schema";
import { ensureSeeded } from "@/db/seed";

export const dynamic = "force-dynamic";

/** Five-quantile CRPS (2 × mean pinball loss), computed inside PostgreSQL from the stored forecasts. */
const crps = (col: "wn3" | "v1" | "omni2") =>
  sql.raw(
    `avg(0.4 * (${[0.1, 0.25, 0.5, 0.75, 0.9]
      .map((q, i) => `greatest(${q} * (y - ${col}[${i + 1}]), ${q - 1} * (y - ${col}[${i + 1}]))`)
      .join(" + ")}))::float8`,
  );

async function history() {
  return db.select().from(verificationRuns).orderBy(desc(verificationRuns.id)).limit(5);
}

export async function GET() {
  try {
    await ensureSeeded();
    return Response.json(await history());
  } catch (e) {
    console.error(e);
    return Response.json({ error: "数据库读取失败" }, { status: 500 });
  }
}

export async function POST() {
  try {
    await ensureSeeded();
    const res = await db.execute(
      sql`select count(*)::int as n, ${crps("wn3")} as wn3, ${crps("v1")} as v1, ${crps("omni2")} as omni2 from forecasts`,
    );
    const r = res.rows[0] as { n: number; wn3: number; v1: number; omni2: number };
    await db.insert(verificationRuns).values({ n: r.n, crpsWn3: r.wn3, crpsV1: r.v1, crpsOmni2: r.omni2 });
    return Response.json(await history());
  } catch (e) {
    console.error(e);
    return Response.json({ error: "验证失败" }, { status: 500 });
  }
}
