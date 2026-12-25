import { cached } from "@/lib/cache";

export const dynamic = "force-dynamic";

const COLLECTIONS = ["sentinel-2-l2a", "landsat-c2-l2", "sentinel-1-rtc"];

export async function GET(req: Request) {
  const q = new URL(req.url).searchParams;
  const collection = q.get("collection") ?? "";
  const bbox = (q.get("bbox") ?? "").split(",").map(Number);
  const date = q.get("date") ?? "";
  if (!COLLECTIONS.includes(collection) || bbox.length !== 4 || bbox.some((x) => !Number.isFinite(x)) || !/^\d{4}-\d{2}-\d{2}$/.test(date))
    return Response.json({ error: "参数无效" }, { status: 400 });
  const end = new Date(`${date}T23:59:59Z`);
  const start = new Date(end.getTime() - 45 * 86400_000);
  const url =
    `https://planetarycomputer.microsoft.com/api/stac/v1/search?collections=${collection}` +
    `&bbox=${bbox.join(",")}&datetime=${start.toISOString()}/${end.toISOString()}&limit=60&sortby=-datetime`;
  try {
    const r = await cached(`v2:${url}`, 3600_000, async () => {
      const res = await fetch(url, { signal: AbortSignal.timeout(20000), cache: "no-store" });
      if (!res.ok) throw new Error(`STAC ${res.status}`);
      const j = (await res.json()) as {
        features: { id: string; bbox: number[]; properties: { datetime: string; "eo:cloud_cover"?: number; platform?: string } }[];
      };
      // share of the requested box inside each scene's footprint rectangle
      const [w, south, e, n] = bbox;
      const cover = (f: number[]) =>
        (Math.max(0, Math.min(e, f[2]) - Math.max(w, f[0])) * Math.max(0, Math.min(n, f[3]) - Math.max(south, f[1]))) /
        ((e - w) * (n - south));
      return JSON.stringify(
        j.features
          .map((f) => ({
            id: f.id,
            coverage: cover(f.bbox),
            time: f.properties.datetime,
            cloud: f.properties["eo:cloud_cover"] ?? null,
            platform: f.properties.platform ?? "",
          }))
          .filter((x) => x.coverage > 0.02)
          // best-covering first (in 10 % steps), newest first within a step
          .sort((x, y) => Math.round(y.coverage * 10) - Math.round(x.coverage * 10) || y.time.localeCompare(x.time))
          .slice(0, 8),
      );
    });
    return Response.json({ items: JSON.parse(r.body) });
  } catch (e) {
    return Response.json({ error: `场景查询失败：${(e as Error).message}` }, { status: 502 });
  }
}
