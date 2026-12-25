import type { Metadata } from "next";
import type { ReactNode } from "react";
import "./globals.css";

export const metadata: Metadata = {
  title: "三维 Navier–Stokes：Lean 验证的整体正则性门槛",
  description: "‖u₀‖₋₁ < (125/47)ν 时解整体存在、唯一、光滑（非千禧年问题的解）",
};

export default function RootLayout({ children }: { children: ReactNode }) {
  return (
    <html lang="zh-CN">
      <body className="bg-stone-50 text-stone-900 antialiased">{children}</body>
    </html>
  );
}
