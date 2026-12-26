# NS 证明审计台

需要 PostgreSQL，环境变量 `DATABASE_URL`。

```sh
npm install && npx drizzle-kit push && npm run build && npm start
```

种子数据在 `src/lib/claims.ts`。结论见 `../docs/ns-status-2026-12.md`。
