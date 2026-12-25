import { and, asc, eq } from "drizzle-orm";
import { db } from "@/db";
import { forecasts } from "@/db/schema";
import { ensureSeeded } from "@/db/seed";

export const dynamic = "force-dynamic";

export async function GET(req: Request) {
  const q = new URL(req.url).searchParams;
  const station = Number(q.get("station"));
  const lead = Number(q.get("lead"));
  if (!Number.isInteger(station) || station < 0 || station > 10000 || ![1, 6, 12, 24].includes(lead)) {
    return Response.json({ error: "参数无效" }, { status: 400 });
  }
  try {
    await ensureSeeded();
    const rows = await db
      .select()
      .from(forecasts)
      .where(and(eq(forecasts.station, station), eq(forecasts.lead, lead)))
      .orderBy(asc(forecasts.init));
    return Response.json(rows);
  } catch (e) {
    console.error(e);
    return Response.json({ error: "数据库读取失败" }, { status: 500 });
  }
}
