#!/bin/bash
# Run N shards; restart any shard that dies before printing SHARD DONE. Logs in logs/shard_K.log
cd "$(dirname "$0")/.."; N=${1:-12}
for K in $(seq 0 $((N-1))); do
  ( until grep -q "SHARD DONE" logs/shard_$K.log 2>/dev/null; do .venv/bin/python src/shard.py $K $N >> logs/shard_$K.log 2>&1; sleep 5; done ) &
done
wait; echo ALL SHARDS DONE > logs/supervise.done
