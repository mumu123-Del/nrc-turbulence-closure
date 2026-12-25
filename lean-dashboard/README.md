# Lean 结果展示页

`../lean/` 中定理的网页说明与数值演示（Next.js + Drizzle + PostgreSQL）。数值曲线仅作演示，不是证明。

```sh
npm ci
echo 'DATABASE_URL=postgresql://USER:PASS@HOST:5432/DB' > .env
npx drizzle-kit push
npm run build && npm start
```
