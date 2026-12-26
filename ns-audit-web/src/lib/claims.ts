import { db } from "@/db";
import { claims } from "@/db/schema";
import { sql } from "drizzle-orm";

export type Status = "checked" | "external" | "conditional" | "open";

export const statusLabel: Record<Status, string> = {
  checked: "本仓库机器检查",
  external: "外部声称 · 本仓库未复核",
  conditional: "条件性",
  open: "未解决",
};

const REPO = "https://github.com/mumu123-Del/nrc-turbulence-closure/blob/folk";
const AB = "https://github.com/tristanbuckmaster/navier-stokes";

export const seed = [
  {
    slug: "openai-forced",
    line: "OpenAI",
    title: "带外力的有限时间爆破（Clay C、D）",
    statement: "存在光滑初值与光滑外力，没有全局光滑解。",
    status: "external",
    detail:
      "2026-09-08 发布论文与 Lean。外力非零，因此不回答无外力的整体正则性 (A)、(B)。arXiv:2610.08144 指出个别引理的 Lean 与论文不一致，但未称定理错误。",
    source: "https://github.com/openai/NavierStokesAndEuler",
  },
  {
    slug: "ab-unforced",
    line: "Alpöge–Buckmaster（Claude 协助）",
    title: "无外力爆破（否定 Clay A、B）",
    statement: "若存在自相似剖面（由数值证书给出），则有无外力爆破解。",
    status: "conditional",
    detail:
      "证书只公布了哈希，区间算术核验代码不在仓库；上游自述打补丁后未重新编译。若成立，整体正则性为假。",
    source: AB,
  },
  {
    slug: "bridge",
    line: "本仓库",
    title: "桥接定理：环面爆破 ⇒ (B) 为假",
    statement: "BreakdownOnTorus → ¬ FeffermanB1",
    status: "checked",
    detail:
      "用上游的命题定义（逐字抄录）对接本仓库的 (B)。检查的是两套表述确实矛盾，不是上游的证明。",
    source: `${REPO}/lean/NS/Bridge.lean`,
  },
  {
    slug: "large",
    line: "本仓库",
    title: "无整体解的初值必然“大”",
    statement: "无整体解 ⇒ ν ≤ (47/125)‖u₀‖₋₁，且任何有限窗口解始终不低于阈值。",
    status: "checked",
    detail: "无条件成立；是小初值定理与续延定理的逆否形式。",
    source: `${REPO}/lean/NS/Bridge.lean`,
  },
  {
    slug: "small",
    line: "本仓库",
    title: "小初值整体光滑解",
    statement: "‖u₀‖₋₁ < (125/47)ν ⇒ 存在唯一的整体光滑解。",
    status: "checked",
    detail: "经典结论（Lei–Lin 型）的形式化，常数略有改进。",
    source: `${REPO}/lean/README.md`,
  },
  {
    slug: "equiv",
    line: "本仓库",
    title: "(B) 的有限时间等价形式",
    statement: "FeffermanB1 ⇔ 每个初值的解都在有限时间内降到阈值以下。",
    status: "checked",
    detail: "数学上不是新结果，也没有降低难度。",
    source: `${REPO}/lean/NS/ClayReduction.lean`,
  },
  {
    slug: "beltrami",
    line: "本仓库（并行会话）",
    title: "大振幅 ABC / Beltrami 流的整体解",
    statement: "curl u₀ = κu₀ ⇒ 任意振幅都有显式整体光滑解，且唯一。",
    status: "checked",
    detail: "经典显式解的形式化。说明初值大并不意味着爆破；只覆盖很特殊的一类初值。已在本轮独立重编复核。",
    source: `${REPO}/lean/NS/Beltrami.lean`,
  },
  {
    slug: "global",
    line: "问题本身",
    title: "无外力整体正则性（Clay A、B）",
    statement: "任意光滑初值的解是否永远光滑？",
    status: "open",
    detail: "本仓库没有解决。外部有一项否定它的条件性声称，尚待独立核验。",
    source: "https://www.claymath.org/millennium/navier-stokes-equation/",
  },
] satisfies Array<{
  slug: string;
  line: string;
  title: string;
  statement: string;
  status: Status;
  detail: string;
  source: string;
}>;

export async function ensureSeed() {
  await db
    .insert(claims)
    .values(seed.map((c, position) => ({ ...c, position })))
    .onConflictDoUpdate({
      target: claims.slug,
      set: {
        line: sql`excluded.line`,
        title: sql`excluded.title`,
        statement: sql`excluded.statement`,
        status: sql`excluded.status`,
        detail: sql`excluded.detail`,
        source: sql`excluded.source`,
        position: sql`excluded.position`,
      },
    });
}
