import { desc } from "drizzle-orm";
import { db } from "@/db";
import { evaluations } from "@/db/schema";
import { evaluate, FAMILIES, type Family } from "@/lib/ns";

export const dynamic = "force-dynamic";

const history = () =>
  db.select().from(evaluations).orderBy(desc(evaluations.id)).limit(10);

export async function GET() {
  try {
    return Response.json({ rows: await history() });
  } catch (e) {
    console.error(e);
    return Response.json({ error: "无法读取记录" }, { status: 500 });
  }
}

export async function POST(request: Request) {
  const body = await request.json().catch(() => null);
  const family = body?.family as Family;
  const ratio = Number(body?.ratio);
  const viscosity = Number(body?.viscosity);
  const seed = Number(body?.seed);
  if (!FAMILIES.includes(family)) return Response.json({ error: "未知初值类型" }, { status: 400 });
  if (!(ratio > 0 && ratio <= 20)) return Response.json({ error: "‖u₀‖₋₁/ν 应在 (0, 20]" }, { status: 400 });
  if (!(viscosity >= 0.1 && viscosity <= 5)) return Response.json({ error: "ν 应在 [0.1, 5]" }, { status: 400 });
  if (!(Number.isInteger(seed) && seed >= 1 && seed <= 1_000_000))
    return Response.json({ error: "种子应为 1 到 1000000 的整数" }, { status: 400 });

  let result;
  try {
    result = evaluate(family, ratio, viscosity, seed);
  } catch (e) {
    return Response.json({ error: e instanceof Error ? e.message : "计算失败" }, { status: 422 });
  }
  try {
    await db.insert(evaluations).values({
      family, seed, ratio, viscosity,
      bound: result.bound,
      peakWeighted: result.bound === null ? null : Math.max(...result.samples.map((s) => s.weighted!)),
      nonlinearRatio: result.nonlinearRatio,
    });
    return Response.json({ result, rows: await history() });
  } catch (e) {
    console.error(e);
    return Response.json({ result, error: "结果已算出，但未能保存" });
  }
}
