import { readFile } from "node:fs/promises";
import path from "node:path";
import { cached } from "@/lib/cache";

export const dynamic = "force-dynamic";

const URLS = [
  "https://celestrak.org/NORAD/elements/gp.php?GROUP=weather&FORMAT=tle",
  "https://celestrak.org/NORAD/elements/gp.php?GROUP=resource&FORMAT=tle",
  "https://celestrak.org/NORAD/elements/gp.php?CATNR=48808&FORMAT=tle",
  "https://celestrak.org/NORAD/elements/gp.php?CATNR=62261&FORMAT=tle",
];

export async function GET() {
  try {
    const r = await cached("tle", 6 * 3600_000, async () => {
      const parts = await Promise.all(
        URLS.map(async (u) => {
          const res = await fetch(u, { signal: AbortSignal.timeout(8000), cache: "no-store" });
          const t = await res.text();
          if (!res.ok || !t.includes("\n1 ")) throw new Error(`celestrak ${res.status}`);
          return t.trimEnd();
        }),
      );
      return parts.join("\n");
    });
    return Response.json({ tle: r.body, fetchedAt: r.at, source: r.stale ? "CelesTrak（缓存旧值）" : "CelesTrak" });
  } catch {
    const tle = await readFile(path.join(process.cwd(), "public/data/tle.txt"), "utf8");
    return Response.json({ tle, fetchedAt: null, source: "仓库内快照（2026-12-25）" });
  }
}
