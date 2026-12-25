import type { Metadata } from "next";
import type { ReactNode } from "react";
import "./globals.css";

export const metadata: Metadata = {
  title: "NCTE · 气象场超分辨率",
  description: "守恒约束的概率降尺度：真实 ERA5 上的训练与独立检验。",
};

export default function RootLayout({ children }: { children: ReactNode }) {
  return (
    <html lang="zh-CN">
      <body className="bg-slate-950 text-slate-300 antialiased">{children}</body>
    </html>
  );
}
