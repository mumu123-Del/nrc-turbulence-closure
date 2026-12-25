import { desc } from "drizzle-orm";
import { db } from "@/db";
import { ensureSchema } from "@/db/ensure";
import { inferenceRuns } from "@/db/schema";
import demo from "@/data/demo.json";
import { fairCrps, infer, type Bundle } from "@/lib/daoceq";

export const dynamic = "force-dynamic";
const bundle = demo as unknown as Bundle;

/** Catalogue of available stations / initialisations plus the latest runs. */
export async function GET() {
  await ensureSchema();
  const runs = await db.select().from(inferenceRuns).orderBy(desc(inferenceRuns.id)).limit(8);
  const stations = Object.entries(bundle.stations)
    .map(([key, s]) => ({ key: Number(key), id: s.id, lat: s.lat, lon: s.lon, elev: s.elev, nearestKm: s.dist[0] }))
    .sort((a, b) => a.id.localeCompare(b.id));
  return Response.json({
    stations,
    inits: [...new Set(bundle.cases.map((c) => c.init))].sort(),
    leads: [...new Set(bundle.cases.map((c) => c.lead))].sort((a, b) => a - b),
    runs,
  });
}

export async function POST(request: Request) {
  const body = (await request.json().catch(() => null)) as
    | { station?: unknown; init?: unknown; lead?: unknown; radiusKm?: unknown; save?: unknown }
    | null;
  const radiusKm = Number(body?.radiusKm ?? 0);
  if (!body || !Number.isFinite(radiusKm) || radiusKm < 0 || radiusKm > 20000) {
    return Response.json({ error: "参数无效" }, { status: 400 });
  }
  const found = bundle.cases.find(
    (c) => c.s === Number(body.station) && c.init === body.init && c.lead === Number(body.lead),
  );
  if (!found) return Response.json({ error: "该站点在这个起报时次没有观测" }, { status: 404 });

  const out = infer(bundle, found, radiusKm);
  const crps = {
    raw: fairCrps(out.raw, found.obs),
    static: fairCrps(out.static, found.obs),
    da: fairCrps(out.da, found.obs),
  };
  // With no neighbours removed the TypeScript result must reproduce the PyTorch export.
  const parity = radiusKm === 0 ? Math.max(...out.da.map((v, i) => Math.abs(v - found.ref.da[i]))) : null;
  if (body.save === true) {
    await ensureSchema();
    await db.insert(inferenceRuns).values({
      station: bundle.stations[String(found.s)].id,
      init: found.init,
      lead: found.lead,
      radiusKm: Math.round(radiusKm),
      crpsRaw: crps.raw,
      crpsStatic: crps.static,
      crpsDa: crps.da,
      explained: out.explained,
    });
  }
  return Response.json({
    ...out,
    nearestKm: Number.isFinite(out.nearestKm) ? out.nearestKm : null,
    obs: found.obs,
    crps,
    parity,
  });
}
