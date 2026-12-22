#!/usr/bin/env python3
"""Headless Table I benchmark: proposed planner vs the authors' implementation of Fan's planner.

Setup of the paper (Sec. VI-A.1): 20 x 20 x 3 m map, 80 random obstacles, a 1 m high barricade across
the map at x = 0, start (-8, 0), goal 16 m away, limits 3 m/s and 4 m/s^2, 50 independent runs per planner.
Every trial starts a new simulator (new random map) and sends the goal as RViz's "2D Nav Goal" would.
If (8, 0) is closer than 0.8 m to an obstacle, the goal is moved along y in 0.5 m steps; a map without any
free goal at x = 8 is replaced by a new one.

A trial succeeds when the vehicle comes within 0.5 m of the planner's goal (the planner's own arrival
test) before the timeout and its path never enters an occupied 0.1 m voxel of the true map.

PASS criterion (fixed before the first run), Table I values in brackets:
  1. success rate of the proposed planner >= 90 %                         [98 %]
  2. mean integral of the squared acceleration within 25 % of the paper   [73.01 m^2/s^3]
  3. proposed planner better than Fan's in both success rate and integral [74 %, 250.10 m^2/s^3]
Criterion 3 is checked only when both planners run. Computing times are reported, not judged.

Environment: TRIALS (5), PLANNERS ("proposed fan"), MAX_VEL (3.0), MAX_ACC (4.0), TIMEOUT (60 s), OUT,
SENSING (depth; "global" gives the planner the whole true map and needs no GPU, unlike the paper),
LAUNCH_ARGS (extra roslaunch arguments, e.g. "lambda6:=0.005 resolution_astar:=0.3").
"""
import csv
import os
import re
import signal
import subprocess
import sys

import numpy as np
import rospy
from geometry_msgs.msg import PoseStamped
from nav_msgs.msg import Odometry
from quadrotor_msgs.msg import PositionCommand
from scipy.spatial import cKDTree
from sensor_msgs import point_cloud2
from sensor_msgs.msg import Image, PointCloud2
from visualization_msgs.msg import Marker

PAPER = {"proposed": (3.36, 73.01, 130.48, 20.50, 98.0), "fan": (3.66, 250.10, 367.86, 46.69, 74.0)}
GOAL_MARKER_ID = 1
VOXEL = 0.1
START_X, GOAL_X = -8.0, 8.0
TIME_RE = {"proposed": re.compile(r"\[kino replan\]: time: ([0-9.eE+-]+)"),
           "fan": re.compile(r"t_search: ([0-9.eE+-]+) t_mp:([0-9.eE+-]+)")}


class Recorder:
    """Keeps the latest messages of the running trial."""

    def __init__(self):
        self.reset()
        rospy.Subscriber("/visual_slam/odom", Odometry, self.odom_cb, queue_size=200)
        rospy.Subscriber("/planning/pos_cmd", PositionCommand, self.cmd_cb, queue_size=200)
        rospy.Subscriber("/map_generator/global_cloud", PointCloud2, self.cloud_cb, queue_size=1)
        rospy.Subscriber("/pcl_render_node/depth", Image, self.depth_cb, queue_size=1, buff_size=2 ** 24)
        rospy.Subscriber("/planning_vis/trajectory", Marker, self.marker_cb, queue_size=50)
        self.goal_pub = rospy.Publisher("/move_base_simple/goal", PoseStamped, queue_size=1)

    def reset(self):
        self.active = False
        self.odom, self.cmd = [], []
        self.cloud = None
        self.depth_count = 0
        self.planner_goal = None

    def odom_cb(self, msg):
        p, v = msg.pose.pose.position, msg.twist.twist.linear
        if self.active:
            self.odom.append((msg.header.stamp.to_sec(), p.x, p.y, p.z, v.x, v.y, v.z))

    def cmd_cb(self, msg):
        if self.active:
            a = msg.acceleration
            self.cmd.append((msg.header.stamp.to_sec(), a.x, a.y, a.z))

    def cloud_cb(self, msg):
        if self.active and self.cloud is None:
            self.cloud = np.array(list(point_cloud2.read_points(msg, field_names=("x", "y", "z"))))

    def depth_cb(self, _msg):
        self.depth_count += 1

    def marker_cb(self, msg):
        if self.active and msg.id == GOAL_MARKER_ID and msg.action == Marker.ADD and msg.points:
            p = msg.points[0]
            self.planner_goal = np.array([p.x, p.y, p.z])


def wait_for(condition, seconds):
    end = rospy.get_time() + seconds
    while rospy.get_time() < end:
        if condition():
            return True
        rospy.sleep(0.05)
    return False


def choose_goal(tree):
    for k in range(0, 19):
        for y in (0.5 * k, -0.5 * k):
            if tree.query([GOAL_X, y, 0.0])[0] >= 0.8:
                return np.array([GOAL_X, y, 0.0])
    return None


def planning_times(planner, log_path):
    with open(log_path, errors="replace") as f:
        found = TIME_RE[planner].findall(f.read())
    if planner == "fan":
        return [1e3 * (float(a) + float(b)) for a, b in found]
    return [1e3 * float(a) for a in found]


def fly(rec, label, timeout, out, need_depth):
    """One flight; returns a dict with the measurements, None if the simulator did not start,
    or an empty dict if the map has no free goal."""
    rec.active = True
    if not wait_for(lambda: rec.cloud is not None and rec.odom and (rec.depth_count > 5 or not need_depth)
                    and rec.goal_pub.get_num_connections() > 0, 40):
        return None
    rospy.sleep(2.0)
    np.savez_compressed(os.path.join(out, label + ".map.npz"), cloud=rec.cloud.astype(np.float32))
    tree = cKDTree(rec.cloud)
    goal = choose_goal(tree)
    if goal is None:
        return {}
    msg = PoseStamped()
    msg.header.frame_id = "world"
    msg.header.stamp = rospy.Time.now()
    msg.pose.position.x, msg.pose.position.y = goal[0], goal[1]
    msg.pose.orientation.w = 1.0
    rec.planner_goal = goal
    t_goal = rospy.get_time()
    rec.goal_pub.publish(msg)

    def arrived():
        pos = np.array(rec.odom[-1][1:4])
        return np.linalg.norm(pos - rec.planner_goal) < 0.5 and np.linalg.norm(rec.planner_goal - goal) <= 3.0

    reached = wait_for(arrived, timeout)
    if reached:
        wait_for(lambda: np.linalg.norm(rec.odom[-1][4:7]) < 0.05, 3.0)
    rec.active = False
    od, cmd = np.array(rec.odom), np.array(rec.cmd).reshape(-1, 4)
    od, cmd = od[od[:, 0] >= t_goal], cmd[cmd[:, 0] >= t_goal]
    np.savetxt(os.path.join(out, label + ".odom.csv"), od, delimiter=",", header="t,x,y,z,vx,vy,vz", comments="")
    np.savetxt(os.path.join(out, label + ".acc.csv"), cmd, delimiter=",", header="t,ax,ay,az", comments="")
    xyz = od[:, 1:4]
    acc2 = float("nan")
    if len(cmd) > 1:
        acc2 = float(np.sum(np.sum(cmd[1:, 1:4] ** 2, axis=1) * np.diff(cmd[:, 0])))
    speed = np.linalg.norm(od[:, 4:7], axis=1)
    moving = od[speed > 0.05, 0]
    ground = xyz[:, 2] < 0.1
    return {"goal_y": goal[1], "end_x": xyz[-1, 0], "end_y": xyz[-1, 1], "reached": reached,
            "collision": bool(tree.query(xyz, p=np.inf)[0].min() < VOXEL / 2),
            "clearance": float(tree.query(xyz)[0].min()), "acc2": acc2,
            "time": float(moving[-1] - moving[0]) if len(moving) else 0.0,
            "length": float(np.linalg.norm(np.diff(xyz, axis=0), axis=1).sum()),
            "ground_share": float(np.linalg.norm(np.diff(xyz, axis=0), axis=1)[ground[1:]].sum()
                                  / max(1e-9, np.linalg.norm(np.diff(xyz, axis=0), axis=1).sum())),
            "z_max": float(xyz[:, 2].max()), "v_max": float(speed.max())}


def trial(rec, planner, index, cfg):
    label = "%s_%02d" % (planner, index)
    log_path = os.path.join(cfg["out"], label + ".launch.log")
    rec.reset()
    with open(log_path, "w") as log:
        proc = subprocess.Popen(["roslaunch", "/opt/demo/tan_headless.launch",
                                 "planning_type:=%d" % (1 if planner == "fan" else 0),
                                 "max_vel:=%s" % cfg["max_vel"], "max_acc:=%s" % cfg["max_acc"],
                                 "global_sensing:=%s" % ("true" if cfg["global"] else "false")] + cfg["extra"],
                                stdout=log, stderr=subprocess.STDOUT)
        try:
            res = fly(rec, label, cfg["timeout"], cfg["out"], not cfg["global"])
        finally:
            rec.active = False
            proc.send_signal(signal.SIGINT)
            proc.wait()
    if res is None:
        print("[trial] %s ERROR: the simulator did not start" % label, flush=True)
        return None
    if not res:
        print("[trial] %s: no free goal at x = %.0f, new map" % (label, GOAL_X), flush=True)
        return trial(rec, planner, index, cfg)
    res.update(planner=planner, trial=index, success=res["reached"] and not res["collision"])
    plan = planning_times(planner, log_path)
    res.update(plan_n=len(plan), plan_sum=float(np.sum(plan)))
    print("[trial] %s %s reached=%s collision=%s acc2=%.2f time=%.2f s length=%.2f m ground=%.0f%% "
          "z_max=%.2f v_max=%.2f clearance=%.2f m goal_y=%.1f plans=%d mean_plan=%.2f ms"
          % (label, "OK" if res["success"] else "FAILED", res["reached"], res["collision"], res["acc2"],
             res["time"], res["length"], 100 * res["ground_share"], res["z_max"], res["v_max"],
             res["clearance"], res["goal_y"], len(plan), np.mean(plan) if plan else float("nan")), flush=True)
    return res


def summarise(planner, rows, errors):
    good = np.array([r["acc2"] for r in rows if r["success"]])
    every = np.array([r["acc2"] for r in rows])
    plans = sum(r["plan_n"] for r in rows)
    comp = sum(r["plan_sum"] for r in rows) / plans if plans else float("nan")
    rate = 100.0 * len(good) / len(rows) if rows else 0.0
    stats = (good.mean(), good.max(), good.std()) if len(good) else (float("nan"),) * 3
    print("[demo] %-8s ours : comp %.2f ms (%d plans), integral of acc^2 mean %.2f max %.2f std %.2f "
          "(successful runs), success %.0f %% (%d/%d), start errors %d; mean over all runs %.2f"
          % (planner, comp, plans, stats[0], stats[1], stats[2], rate, len(good), len(rows), errors,
             every.mean() if len(every) else float("nan")))
    print("[demo] %-8s paper: comp %.2f ms, integral of acc^2 mean %.2f max %.2f std %.2f, success %.0f %%"
          % ((planner,) + PAPER[planner]), flush=True)
    return rate, stats[0]


def main():
    cfg = {"out": os.environ["OUT"], "max_vel": os.environ.get("MAX_VEL", "3.0"),
           "max_acc": os.environ.get("MAX_ACC", "4.0"), "timeout": float(os.environ.get("TIMEOUT", "60")),
           "global": os.environ.get("SENSING", "depth") == "global",
           "extra": os.environ.get("LAUNCH_ARGS", "").split()}
    planners = os.environ.get("PLANNERS", "proposed fan").split()
    trials = int(os.environ.get("TRIALS", "5"))
    rospy.init_node("tan_benchmark", disable_signals=True)
    rec = Recorder()
    rows, errors = [], {p: 0 for p in planners}
    for i in range(1, trials + 1):
        for planner in planners:
            res = trial(rec, planner, i, cfg)
            if res is None:
                errors[planner] += 1
            else:
                rows.append(res)
    if rows:
        with open(os.path.join(cfg["out"], "trials.csv"), "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    result = {p: summarise(p, [r for r in rows if r["planner"] == p], errors[p]) for p in planners}
    checks = []
    if "proposed" in result:
        rate, acc2 = result["proposed"]
        checks.append(("success >= 90 %", rate >= 90.0))
        checks.append(("integral within 25 % of 73.01", abs(acc2 - 73.01) <= 0.25 * 73.01))
        if "fan" in result:
            checks.append(("better than Fan's", rate > result["fan"][0] and acc2 < result["fan"][1]))
    text = ", ".join("%s: %s" % (name, "yes" if ok else "NO") for name, ok in checks)
    passed = bool(checks) and all(ok for _, ok in checks)
    print("[demo] RESULT: %s (%s)" % ("PASS" if passed else "FAIL", text), flush=True)
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
