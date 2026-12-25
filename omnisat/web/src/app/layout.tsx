import type { Metadata } from "next";
import type { ReactNode } from "react";
import "./globals.css";

export const metadata: Metadata = {
  title: "OMNI-2 · 与 WeatherNext 3 的同条件对比",
  description: "多源卫星、气溶胶、雨滴谱与站点观测同化的预注册检验结果。",
};

export default function RootLayout({ children }: { children: ReactNode }) {
  return (
    <html lang="zh-CN">
      <body className="bg-slate-950 text-slate-100 antialiased">{children}</body>
    </html>
  );
}
