"use client";

import { useState } from "react";
import { REGIONS, VARIABLES } from "./labels";

export type ForecastScore = {
  experiment: string;
  truth: string;
  region: string;
  method: string;
  lead: number;
  variable: string;
  crps: number;
  rmse: number;
  spreadSkill: number;
};

export const FORECAST_METHODS: Record<string, Record<string, string>> = {
  calibration: {
    fgn: "WeatherNext 2 原始预报",
    pixel: "逐格点偏差 + 离散度校准（强基线）",
    neural_ea: "神经逐成员校准（只用东亚训练）",
    neural_all: "神经逐成员校准（三区域训练）",
    hybrid: "混合：逐格点 + 神经（本框架）",
  },
  chain: {
    native: "WeatherNext 2 原生 0.25°",
    coarse_bicubic: "1.5° 粗场 + 双三次插值",
    coarse_downscaled: "1.5° 粗场 + 我们的守恒降尺度",
  },
};

const TRUTHS: Record<string, string> = { t0: "真值：ECMWF HRES 分析场", era5: "真值：ERA5 再分析" };
const fmt = (x: number) => (x >= 100 ? x.toFixed(1) : x >= 10 ? x.toFixed(2) : x.toFixed(3));

export default function ForecastBoard({ scores, experiment }: { scores: ForecastScore[]; experiment: "calibration" | "chain" }) {
  const [region, setRegion] = useState("eastasia");
  const [truth, setTruth] = useState("t0");
  const [lead, setLead] = useState(24);
  const methods = FORECAST_METHODS[experiment];
  const keys = Object.keys(methods);
  const subset = scores.filter(
    (s) => s.experiment === experiment && s.truth === truth && s.region === region && s.lead === lead,
  );

  return (
    <div>
      <div className="flex flex-wrap gap-3">
        <select aria-label="区域" value={region} onChange={(e) => setRegion(e.target.value)} className="control">
          {Object.entries(REGIONS).map(([k, v]) => (
            <option key={k} value={k}>{v}</option>
          ))}
        </select>
        <select aria-label="真值" value={truth} onChange={(e) => setTruth(e.target.value)} className="control">
          {Object.entries(TRUTHS).map(([k, v]) => (
            <option key={k} value={k}>{v}</option>
          ))}
        </select>
        <select aria-label="预报时效" value={lead} onChange={(e) => setLead(Number(e.target.value))} className="control">
          {[24, 72, 120].map((h) => (
            <option key={h} value={h}>提前 {h} 小时</option>
          ))}
        </select>
      </div>
      <div className="mt-4 overflow-x-auto">
        <table className="w-full min-w-[720px] text-sm tabular-nums">
          <thead className="text-left text-slate-400">
            <tr className="border-b border-slate-700">
              <th className="py-2 pr-3 font-medium">CRPS（越低越好）</th>
              {Object.values(VARIABLES).map((v) => (
                <th key={v.label} className="px-3 font-medium">{v.label}（{v.unit}）</th>
              ))}
            </tr>
          </thead>
          <tbody>
            {keys.map((m) => (
              <tr key={m} className="border-b border-slate-800">
                <td className="py-2 pr-3 text-slate-200">{methods[m]}</td>
                {Object.keys(VARIABLES).map((variable) => {
                  const row = subset.find((s) => s.method === m && s.variable === variable);
                  const base = subset.find((s) => s.method === keys[0] && s.variable === variable);
                  if (!row || !base) return <td key={variable} className="px-3">—</td>;
                  const change = 100 * (row.crps / base.crps - 1);
                  return (
                    <td key={variable} className="px-3" title={`RMSE ${fmt(row.rmse)}，离散/误差比 ${row.spreadSkill.toFixed(2)}`}>
                      {fmt(row.crps)}
                      {m !== keys[0] && (
                        <span className={`ml-2 text-xs ${change < 0 ? "text-emerald-300" : "text-rose-300"}`}>
                          {change > 0 ? "+" : ""}{change.toFixed(1)}%
                        </span>
                      )}
                    </td>
                  );
                })}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="mt-2 text-xs text-slate-500">百分比相对第一行。鼠标悬停可看集合均值 RMSE 和离散/误差比。</p>
    </div>
  );
}
