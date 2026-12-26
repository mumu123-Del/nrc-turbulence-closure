import type { Results, Track } from "@/lib/types";

const GROUPS: [string, string][] = [
  ["all", "全部"], ["lead1", "+1 h"], ["lead6", "+6 h"], ["lead12", "+12 h"], ["lead24", "+24 h"],
  ["us", "美国"], ["asia", "东亚"],
];
const TRACKS: [Track, string][] = [["known", "已知站（可用自身 t0 观测）"], ["unseen", "留出站（从不使用自身观测）"]];

const MODELS: [string, string][] = [
  ["wn3", "WeatherNext 3 站点头"], ["linear", "线性订正"], ["v1", "OMNI-Δ v1"], ["graph", "图注意力"],
  ["graph_dsd", "图注意力+雨滴谱"], ["omni2", "OMNI-2"],
];

export const pct = (a: number, b: number) => `${b >= a ? "−" : "+"}${Math.abs((1 - a / b) * 100).toFixed(1)}%`;

export function ScoreTables({ r }: { r: Results }) {
  return (
    <div className="space-y-6">
      {TRACKS.map(([track, label]) => (
        <div key={track} className="overflow-x-auto rounded-xl border border-slate-800 bg-slate-900/60 p-4">
          <h3 className="mb-2 font-semibold text-sky-300">{label}</h3>
          <table className="w-full min-w-[720px] text-sm">
            <thead className="text-slate-400">
              <tr>
                <th className="py-1 text-left font-normal">CRPS（°C，越低越好）</th>
                <th className="text-right font-normal">样本</th>
                {MODELS.map(([k, n]) => <th key={k} className="px-2 text-right font-normal">{n}</th>)}
                <th className="text-right font-normal">OMNI-2 对 WN3</th>
              </tr>
            </thead>
            <tbody className="tabular-nums">
              {GROUPS.map(([g, gl]) => {
                const g2 = r.r2.tracks[track][g];
                const g1 = r.r1.tracks[track].groups[g];
                const val = (k: string) => (k === "linear" ? g1.linear.crps : g2[k].crps);
                const best = Math.min(...MODELS.map(([k]) => val(k)));
                return (
                  <tr key={g} className="border-t border-slate-800">
                    <td className="py-1">{gl}</td>
                    <td className="text-right text-slate-500">{g2.n}</td>
                    {MODELS.map(([k]) => (
                      <td key={k} className={`px-2 text-right ${val(k) === best ? "font-bold text-emerald-300" : ""}`}>
                        {val(k).toFixed(3)}
                      </td>
                    ))}
                    <td className="text-right">{pct(g2.omni2.crps, g2.wn3.crps)}</td>
                  </tr>
                );
              })}
            </tbody>
          </table>
        </div>
      ))}
    </div>
  );
}

export function Hypotheses({ r }: { r: Results }) {
  const fmt = (ci: [number, number]) => `[${ci[0].toFixed(3)}, ${ci[1].toFixed(3)}]`;
  const verdict = (ci: [number, number]) => (ci[1] < 0 ? "成立" : ci[0] > 0 ? "相反（变差）" : "不显著");
  const known = r.r1.tracks.known.groups;
  const unseen = r.r1.tracks.unseen.groups;
  const rows: [string, string, string, string][] = [];
  const h1 = [1, 6, 12, 24].map((l) => known[`lead${l}`].wn3.full_minus_this_ci!);
  const red1 = 1 - known.lead1.full.crps / known.lead1.wn3.crps;
  rows.push(["H1", "v1 已知站各时效优于 WN3，且 +1 h 降低 ≥10%", h1.every((c) => c[1] < 0) && red1 >= 0.1 ? "成立" : "不成立",
    `+1 h 降低 ${(red1 * 100).toFixed(1)}%；${h1.map(verdict).join(" / ")}`]);
  const add = (id: string, text: string, ci: [number, number]) => rows.push([id, text, verdict(ci), `ΔCRPS 95% CI ${fmt(ci)}`]);
  add("H2", "v1 留出站优于 WN3", unseen.all.wn3.full_minus_this_ci!);
  add("H3", "卫星多波段有用（完整版对去卫星版，已知站）", known.all.nosat.full_minus_this_ci!);
  add("H4", "气溶胶有用（对去气溶胶版）", known.all.noaero.full_minus_this_ci!);
  add("H5", "Sentinel-2/Landsat 有用（留出站）", unseen.all.nostatic.full_minus_this_ci!);
  add("H6", "深度模型优于线性订正（已知站）", known.all.linear.full_minus_this_ci!);
  if (r.dsd) {
    const [lo, hi] = r.dsd.auc_difference_ci;
    rows.push(["H7", "16 波段判雨优于单一 10.3 µm", lo > 0 ? "成立" : hi < 0 ? "相反（变差）" : "不显著", `ΔAUC 95% CI ${fmt([lo, hi])}`]);
  }
  for (const [t, name] of TRACKS) {
    add(`H8 ${t === "known" ? "已知" : "留出"}`, `OMNI-2 优于 v1（${name.slice(0, 3)}）`, r.r2.tracks[t].all.ci.omni2_minus_v1);
    add(`H9 ${t === "known" ? "已知" : "留出"}`, "雨滴谱预训练改进图模型", r.r2.tracks[t].all.ci.dsd_minus_graph);
    add(`H10 ${t === "known" ? "已知" : "留出"}`, "因果在线订正有用", r.r2.tracks[t].all.ci.correction_minus_blend);
  }
  add("H11", "OMNI-2 留出站优于 WN3", r.r2.tracks.unseen.all.ci.omni2_minus_wn3);
  return (
    <div className="overflow-x-auto rounded-xl border border-slate-800 bg-slate-900/60 p-4">
      <table className="w-full min-w-[640px] text-sm">
        <tbody>
          {rows.map(([id, text, v, detail]) => (
            <tr key={id} className="border-t border-slate-800 first:border-0">
              <td className="py-1 pr-2 text-slate-400">{id}</td>
              <td className="pr-2">{text}</td>
              <td className={`pr-2 font-semibold ${v === "成立" ? "text-emerald-300" : v === "不显著" ? "text-amber-300" : "text-rose-300"}`}>{v}</td>
              <td className="text-slate-500">{detail}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}
