import { asc } from "drizzle-orm";
import { db } from "@/db";
import { stations } from "@/db/schema";
import { ensureSeeded } from "@/db/seed";

export const dynamic = "force-dynamic";

export async function GET() {
  try {
    await ensureSeeded();
    return Response.json(await db.select().from(stations).orderBy(asc(stations.idx)));
  } catch (e) {
    console.error(e);
    return Response.json({ error: "数据库读取失败" }, { status: 500 });
  }
}
