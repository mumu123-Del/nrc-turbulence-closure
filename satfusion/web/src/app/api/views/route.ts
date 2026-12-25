import { desc, eq } from "drizzle-orm";
import { db } from "@/db";
import { ensureTables } from "@/db/ensure";
import { savedViews } from "@/db/schema";

export const dynamic = "force-dynamic";

export async function GET() {
  await ensureTables();
  return Response.json(await db.select().from(savedViews).orderBy(desc(savedViews.id)).limit(30));
}

export async function POST(req: Request) {
  const body = (await req.json().catch(() => null)) as { name?: string; config?: unknown } | null;
  const name = body?.name?.trim().slice(0, 80);
  if (!name || !body?.config || typeof body.config !== "object" || JSON.stringify(body.config).length > 4000)
    return Response.json({ error: "名称或配置无效" }, { status: 400 });
  await ensureTables();
  const [row] = await db.insert(savedViews).values({ name, config: body.config }).returning();
  return Response.json(row);
}

export async function DELETE(req: Request) {
  const id = Number(new URL(req.url).searchParams.get("id"));
  if (!Number.isInteger(id)) return Response.json({ error: "id 无效" }, { status: 400 });
  await ensureTables();
  await db.delete(savedViews).where(eq(savedViews.id, id));
  return Response.json({ ok: true });
}
