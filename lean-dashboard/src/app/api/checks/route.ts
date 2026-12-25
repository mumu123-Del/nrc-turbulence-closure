import { desc } from "drizzle-orm";
import { db } from "@/db";
import { checks } from "@/db/schema";
import { evaluate, makeField, type Family } from "@/lib/ns";

export const dynamic = "force-dynamic";

const families: Family[] = ["random", "taylor-green", "shear", "two-shell"];

export async function GET() {
  try {
    const rows = await db.select().from(checks).orderBy(desc(checks.id)).limit(12);
    return Response.json({ rows });
  } catch (error) {
    console.error(error);
    return Response.json({ error: "无法读取记录" }, { status: 500 });
  }
}

export async function POST(request: Request) {
  const body = await request.json().catch(() => null);
  const family = families.find((f) => f === body?.family);
  const seed = Number(body?.seed);
  const amplitude = Number(body?.amplitude);
  const viscosity = Number(body?.viscosity);
  if (!family || !Number.isInteger(seed) || seed < 1 || seed > 1e9 ||
      !(amplitude > 0 && amplitude <= 1e6) || !(viscosity > 0 && viscosity <= 1e6)) {
    return Response.json({ error: "参数无效：种子为 1 到 10⁹ 的整数，振幅与黏性为正数" }, { status: 400 });
  }
  const r = evaluate(makeField(family, seed));
  const row = {
    family, seed, amplitude, viscosity,
    modes: r.modes,
    criticalNorm: r.low * amplitude,
    ratio: r.ratio,
  };
  try {
    const [saved] = await db.insert(checks).values(row).returning();
    return Response.json({ row: saved });
  } catch (error) {
    console.error(error);
    return Response.json({ error: "计算完成但写入数据库失败" }, { status: 500 });
  }
}
