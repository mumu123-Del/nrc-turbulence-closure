# Lean 结果的网页实验台

```sh
echo 'DATABASE_URL=postgresql://USER:PASS@HOST:5432/DB' > .env
npm ci && npx drizzle-kit push && npm run build && npm start
```
