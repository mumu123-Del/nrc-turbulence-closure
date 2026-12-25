# 交接（给下一轮对话）

状态：代码已写完；第一批消融训练正在进行，结果尚未产出。

- 复现：`pip install -r requirements.txt`，`python -m wsr.data --out /tmp/wsr-data`（约 2 分钟），`DATA=/tmp/wsr-data bash run_experiments.sh`
- 评测：`python -m wsr.evaluate --data /tmp/wsr-data --runs runs --out results`
- 推送密钥由用户在对话中临时提供，绝不能写进任何文件或提交。
