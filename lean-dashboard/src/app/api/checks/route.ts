import { desc } from "drizzle-orm";
import { NextResponse } from "next/server";
import { db } from "@/db";
import { checks } from "@/db/schema";
import { analyse, CONSTANT, parseModes } from "@/lib/crit";

export const dynamic = "force-dynamic";

export async function GET() {
  const rows = await db.select().from(checks).orderBy(desc(checks.id)).limit(12);
  return NextResponse.json(rows);
}

export async function POST(request: Request) {
  const body = await request.json().catch(() => null);
  const modes = parseModes(body?.modes);
  const nu = Number(body?.nu);
  if (!modes || !Number.isFinite(nu) || nu <= 0) {
    return NextResponse.json({ error: "需要 ν > 0，以及 1–64 个模态（k 为整数向量）" }, { status: 400 });
  }
  const name = String(body?.name || "未命名").slice(0, 60);
  const { crit, projected } = analyse(modes);
  const covered = CONSTANT * crit < nu;
  const [row] = await db.insert(checks).values({ name, nu, modes, critNorm: crit, covered }).returning();
  return NextResponse.json({ ...row, projected });
}
