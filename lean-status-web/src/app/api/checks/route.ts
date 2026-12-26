import { desc } from "drizzle-orm";
import { db } from "@/db";
import { checks } from "@/db/schema";
import { evaluate, PRESETS, type Preset } from "@/lib/presets";

export const dynamic = "force-dynamic";

const recent = () => db.select().from(checks).orderBy(desc(checks.id)).limit(10);

export async function GET() {
  return Response.json(await recent());
}

export async function POST(req: Request) {
  const body = (await req.json().catch(() => null)) as Record<string, unknown> | null;
  const preset = body?.preset;
  const amplitude = Number(body?.amplitude);
  const frequency = Number(body?.frequency);
  const viscosity = Number(body?.viscosity);
  if (
    typeof preset !== "string" || !Object.hasOwn(PRESETS, preset) ||
    !Number.isFinite(amplitude) || Math.abs(amplitude) > 1e9 ||
    !Number.isInteger(frequency) || frequency < 1 || frequency > 1e6 ||
    !Number.isFinite(viscosity) || viscosity <= 0 || viscosity > 1e9
  ) {
    return Response.json({ error: "参数无效：黏性须为正，频率须为正整数。" }, { status: 400 });
  }
  const result = evaluate(preset as Preset, amplitude, frequency, viscosity);
  await db.insert(checks).values({ preset, amplitude, frequency, viscosity, ...result });
  return Response.json(await recent());
}
