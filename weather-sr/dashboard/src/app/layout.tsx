import type { Metadata } from "next";
import type { ReactNode } from "react";
import "./globals.css";

export const metadata: Metadata = {
  title: "NCTE · 气象超分辨率与预报校准",
  description: "守恒约束的概率降尺度，以及在 WeatherNext 2 真实预报上的校准检验。",
};

export default function RootLayout({ children }: { children: ReactNode }) {
  return (
    <html lang="zh-CN">
      <body className="bg-slate-950 text-slate-300 antialiased">{children}</body>
    </html>
  );
}
