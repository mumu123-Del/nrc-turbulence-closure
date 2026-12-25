"use client";

import { useState } from "react";
import { METHODS, REGIONS, VARIABLES } from "./labels";

export type Score = {
  region: string;
  method: string;
  variable: string;
  rmse: number;
  crps: number;
  conservationError: number;
  powerRatio: number;
  spreadSkill: number | null;
};

const order = Object.keys(METHODS);
const fmt = (x: number) => (x >= 100 ? x.toFixed(1) : x >= 10 ? x.toFixed(2) : x.toFixed(3));

export default function ScoreBoard({ scores }: { scores: Score[] }) {
  const [region, setRegion] = useState("eastasia");
  const [variable, setVariable] = useState("2m_temperature");
  const rows = scores
    .filter((s) => s.region === region && s.variable === variable)
    .sort((a, b) => order.indexOf(a.method) - order.indexOf(b.method));
  const best = (key: "rmse" | "crps") => Math.min(...rows.map((r) => r[key]));
  const worst = Math.max(...rows.map((r) => r.crps));
  const unit = VARIABLES[variable].unit;

  return (
    <div>
      <div className="flex flex-wrap gap-3">
        <select aria-label="区域" value={region} onChange={(e) => setRegion(e.target.value)} className="control">
          {Object.entries(REGIONS).map(([k, v]) => (
            <option key={k} value={k}>{v}</option>
          ))}
        </select>
        <select aria-label="变量" value={variable} onChange={(e) => setVariable(e.target.value)} className="control">
          {Object.entries(VARIABLES).map(([k, v]) => (
            <option key={k} value={k}>{v.label}</option>
          ))}
        </select>
      </div>
      <div className="mt-4 overflow-x-auto">
        <table className="w-full min-w-[760px] text-sm">
          <thead className="text-left text-slate-400">
            <tr className="border-b border-slate-700">
              <th className="py-2 pr-3 font-medium">方法</th>
              <th className="px-3 font-medium">RMSE（{unit}）</th>
              <th className="w-56 px-3 font-medium">CRPS（{unit}，越低越好）</th>
              <th className="px-3 font-medium">小尺度功率比</th>
              <th className="px-3 font-medium">守恒最大误差</th>
              <th className="px-3 font-medium">离散/误差比</th>
            </tr>
          </thead>
          <tbody className="tabular-nums">
            {rows.map((r) => (
              <tr key={r.method} className="border-b border-slate-800">
                <td className="py-2 pr-3 text-slate-200">{METHODS[r.method] ?? r.method}</td>
                <td className={`px-3 ${r.rmse === best("rmse") ? "font-semibold text-emerald-300" : ""}`}>{fmt(r.rmse)}</td>
                <td className="px-3">
                  <div className="flex items-center gap-2">
                    <span className={`w-14 ${r.crps === best("crps") ? "font-semibold text-emerald-300" : ""}`}>{fmt(r.crps)}</span>
                    <div className="h-2 flex-1 rounded bg-slate-800">
                      <div className="h-2 rounded bg-sky-500" style={{ width: `${(100 * r.crps) / worst}%` }} />
                    </div>
                  </div>
                </td>
                <td className="px-3">{r.powerRatio.toFixed(2)}</td>
                <td className="px-3">{r.conservationError.toExponential(1)}</td>
                <td className="px-3">{r.spreadSkill === null ? "—" : r.spreadSkill.toFixed(2)}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="mt-3 text-xs text-slate-500">
        单值方法的 CRPS 等于平均绝对误差。小尺度功率比是波长小于 3° 部分的功率与 ERA5 之比，1 为理想值。集合模型的 RMSE 按 8 成员平均计算。
      </p>
    </div>
  );
}
