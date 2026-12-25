import type { Metadata } from "next";
import type { ReactNode } from "react";
import "./globals.css";

export const metadata: Metadata = {
  title: "天目 SatFusion · 多星三维大气重构",
  description: "Himawari × GOES 双星立体云高、多星波段叠加、极轨卫星动画与三维气溶胶输送。",
};

export default function RootLayout({ children }: { children: ReactNode }) {
  return (
    <html lang="zh-CN">
      <body className="min-h-screen bg-[#070d1a] text-slate-200 antialiased">{children}</body>
    </html>
  );
}
