# 交接：审计与桥接线

**整体正则性问题没有解决。** 先读 `../docs/ns-status-2026-12.md`。

## 已完成
- `NS/Bridge.lean`：`BreakdownOnTorus → ¬ FeffermanB1`，以及“无解初值必然大”的两条无条件推论。
- `verify_bridge.log`：0e96044 快照全量 `lake build` 通过；公理只有 propext / Classical.choice / Quot.sound。
  并行会话提交的 `Beltrami`、`Large`、`Residual` 随后在 c012e7a 上另行复核通过：`verify_independent_c012e7a.log`。
- 网页 `../ns-audit-web/`。

## 复查
```sh
cd lean && lake exe cache get && lake build NS.ClayReduction NS.Bridge && lake env lean CheckBridge.lean
python3 check_upstream_defs.py <上游 clone>/lean/Challenge.lean
```
`NS/Bridge.lean` 故意没有加进 `NS.lean`（另一会话在改那些文件），合并空闲时可加。

## 下一步
1. 运行 `../scripts/watch_ns_upstream.sh`。证书发布后：核对哈希（注意上游 issue #8：算法与序列化未说明），
   独立实现区间算术检查 `CellSystemCondition`。
2. 找一台 ≥64 GB 的机器编译上游 `lean/`（约 2270 个文件；本沙箱 4 GB，没有尝试），跑 comparator。
3. 上面两步做完之前，不要把爆破当作已证，也不要投入“证明大初值整体正则性”。

不要把任何访问令牌写进仓库。
