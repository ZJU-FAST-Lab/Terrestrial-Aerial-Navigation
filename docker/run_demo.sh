#!/bin/bash
# Headless comparison of the two planners of Table I (see benchmark.py for the options and criterion).
source /opt/ros/noetic/setup.bash
source /catkin_ws/devel/setup.bash
OUT=${OUT:-$(mktemp -d -t tan_demo.XXXXXX)}
export OUT
export ROS_LOG_DIR="$OUT/roslog"
mkdir -p "$ROS_LOG_DIR"
if [ "${SENSING:-depth}" != "global" ] && ! nvidia-smi -L; then
  echo "[demo] RESULT: FAIL (no GPU: the depth renderer needs CUDA, run with --gpus all or -e SENSING=global)"
  exit 1
fi
roscore -p "${ROS_MASTER_URI##*:}" > "$OUT/roscore.log" 2>&1 &
CORE=$!
for _ in $(seq 1 30); do rostopic list > /dev/null 2>&1 && break; sleep 1; done
python3 /opt/demo/benchmark.py
RC=$?
kill -INT $CORE
wait $CORE 2> /dev/null
exit $RC
