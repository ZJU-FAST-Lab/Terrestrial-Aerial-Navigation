---
venue: RAL
year: 2022
repo: ZJU-FAST-Lab__Terrestrial-Aerial-Navigation
url: https://github.com/ZJU-FAST-Lab/Terrestrial-Aerial-Navigation
commit: b95ee31
paper: Autonomous and Adaptive Navigation for Terrestrial-Aerial Bimodal Vehicles
languages: C++, CUDA, Python
ros: ROS 1 Noetic
upstream_docker: none
replication_files: Dockerfile, docker/run_demo.sh, docker/benchmark.py, docker/tan_headless.launch
base_image: nvidia/cuda:11.1.1-devel-ubuntu20.04
gpu_required: "optional (needed for the paper's setup: the planner's depth images are rendered with CUDA; a CPU mode gives the planner the whole true map)"
data: "synthetic (the repo's own random maps, as in the paper: 20 x 20 m, 80 obstacles, 1 m barricade)"
demo: "headless Table I comparison: proposed planner and the authors' version of Fan's planner on random maps, goal 16 m away behind a barricade; success rate, integral of squared acceleration and computing time"
run_command: docker build --progress=plain -t osrr/zju-fast-lab__terrestrial-aerial-navigation:demo . && docker run --rm --gpus all -e TRIALS=50 osrr/zju-fast-lab__terrestrial-aerial-navigation:demo
result: partial
result_detail: "Table I, 2 runs of 50 maps per planner: proposed 94 % (46/49) and 96 % (48/50) success vs 98 % in the paper; integral of squared acceleration 45.8 and 43.5 vs 73.01 m2/s3 (lower than the paper, outside our 25 % band, so [demo] RESULT: FAIL); planning 1.9 and 1.7 ms vs 3.36 ms; Fan's baseline 22 % and 12 % success vs 74 %, integral 524 and 604 vs 250.10; the ranking of the paper holds; Table II needs the real vehicle"
fixes: "CUDA architecture set to sm_86; poly_traj_server (baseline trajectory server, deleted upstream) restored from commit 3602623 with the missing catkin_package(); missing return in Astar::timeToIndex added (baseline crashed); NLopt 2.7.1 from source; -march=native removed; headless launch and goal publisher instead of RViz; all changes in the image copy only"
image_size: 9.3 GB
build_minutes: 5
work_minutes: 95
date: "2026-12-22"
---

## Summary

The planner builds on ROS Noetic with CUDA 11.1 and runs headless. The repository's default simulation is the
setup of the paper's planning benchmark (Table I): 20 x 20 m, 80 random obstacles, a barricade, 16 m from start to
goal. It also still contains the baseline of that table (Fan's planner, `manager/planning_type` 1), but the baseline
crashed and its trajectory server had been deleted; both were repaired in the image, so both rows of Table I were run.

In two runs of 50 random maps per planner, the proposed planner succeeded in 94 % and 96 % of the trials (paper: 98 %).
Its trajectories were smoother than reported (45.8 and 43.5 m²/s³ against 73.01), which falls outside the 25 % band
fixed before the first run, so the demo prints `FAIL`. Fan's baseline did much worse than in the paper (22 % and 12 %
against 74 %). The paper's ranking holds in both runs.

The result is `partial`: two of the paper's four compared quantities for the proposed planner are not close to ours,
the baseline row does not match, and Table II and the field experiments need the real vehicle.

## Repository

- `src/TIE_navigation`: Fast-Planner extended to rolling and flying. `plan_manage` (state machine, planner manager,
  B-spline server), `path_searching` (hybrid kinodynamic A*; A* for the baseline), `bspline_opt` (NLopt), `plan_env`.
- `src/uav_simulator`: `map_generator` (random blocks and a 1 m high barricade at x = 0), `fake_drone` (ideal tracking:
  odometry equals the command), `local_sensing` (CUDA depth renderer).
- The terrestrial controller of the paper (Sec. IV, Table II) is not in this repository. The hardware design is in the
  separate TABV-Platform repository.

## Steps

1. Paper from arXiv 2109.04706v2 (text with `pdftotext`; Table I also read from the page image). Target: Table I.
   Protocol in Sec. VI-A.1: 50 independent runs, 20 x 20 x 3 m, 80 obstacles, "huge barricade", start to goal 16 m,
   limits 3 m/s and 4 m/s². The paper does not define "success".
2. Issues: #2 and #4 report that without CUDA the planner sees no obstacles. Confirmed in the code: the CPU renderer
   publishes only a point cloud (`pointcloud_render_node.cpp:175`) and the planner subscribes to depth images. The GPU
   renderer was therefore used. #3 is about the missing `poly_traj_server_node` (step 5).
3. Pass criterion, written in `docker/benchmark.py` before the first run and not changed:
   (1) success of the proposed planner at least 90 %; (2) mean integral of the squared
   acceleration within 25 % of 73.01 m²/s³; (3) proposed better than Fan's in both. Success = the vehicle comes within
   0.5 m of the planner's goal (the planner's own arrival test) within 60 s and its path never enters an occupied
   0.1 m voxel of the true map. Computing times are reported, not judged, because the host is shared.
4. The build took 5 min 17 s, without errors. `docker/tan_headless.launch` is `kino_replan.launch` plus `simulator.xml`
   without RViz and `odom_visualization`, with the limits and height of the paper (the repository has 2.5 m/s, 2 m/s²
   and 5 m).
5. First check (`run0`, 1 map each): the proposed planner reached the goal; the baseline failed twice:
   - `Segmentation fault` in `libpath_searching.so`: `Astar::timeToIndex` has no `return` (`astar.cpp:400`). Added.
   - `Cannot locate node of type [poly_traj_server_node]` (issue #3): commit 2b36efa removed `catkin_package()`, so the
     program is not built where roslaunch looks. The package was later deleted (b95ee31). It is restored from 3602623
     with an empty `catkin_package()`.
6. `run0b` (baseline only, 2 maps): the baseline runs.
7. `run1`: 50 maps per planner. One map of the proposed planner had no free goal at x = 8, so that trial was void
   (`start errors 1`), leaving 49. After this run the script redraws such a map (none occurred in `run2` or `run3`),
   and options for CPU sensing and extra launch arguments were added.
8. `run_cpu` (5 maps, no GPU, upstream switch `sdf_map/global_sensing` = true), `run2` (repeat of `run1`), and `run3`
   (25 maps with two parameter values of the first release of May 2022: `lambda6` 0.005, changed to 0.0001 in b95ee31,
   and `resolution_astar` 0.3, changed to 0.2 in 19d2776 on the day of the release;
   the second one is used only by the baseline).

## Result

Output of `run2`:

```
[demo] proposed ours : comp 1.67 ms (694 plans), integral of acc^2 mean 43.49 max 80.43 std 13.22 (successful runs), success 96 % (48/50), start errors 0; mean over all runs 43.45
[demo] proposed paper: comp 3.36 ms, integral of acc^2 mean 73.01 max 130.48 std 20.50, success 98 %
[demo] fan      ours : comp 2.75 ms (1190 plans), integral of acc^2 mean 604.34 max 1372.24 std 415.93 (successful runs), success 12 % (6/50), start errors 0; mean over all runs 785.71
[demo] fan      paper: comp 3.66 ms, integral of acc^2 mean 250.10 max 367.86 std 46.69, success 74 %
[demo] RESULT: FAIL (success >= 90 %: yes, integral within 25 % of 73.01: NO, better than Fan's: yes)
```

Table I, paper and ours (integral over successful trials, m²/s³):

| Planner | Source | Comp. time (ms) | Mean | Max | Std | Success |
| --- | --- | --- | --- | --- | --- | --- |
| Proposed | paper | 3.36 | 73.01 | 130.48 | 20.50 | 98 % |
| Proposed | run1 | 1.91 | 45.80 | 84.70 | 14.83 | 94 % (46/49) |
| Proposed | run2 | 1.67 | 43.49 | 80.43 | 13.22 | 96 % (48/50) |
| Proposed | run3 (2022 parameters) | 1.40 | 52.38 | 86.87 | 17.40 | 100 % (25/25) |
| Proposed | run_cpu (whole map known) | 1.44 | 38.76 | 45.42 | 7.72 | 100 % (5/5) |
| Fan's | paper | 3.66 | 250.10 | 367.86 | 46.69 | 74 % |
| Fan's | run1 | 3.14 | 524.11 | 942.50 | 203.61 | 22 % (11/50) |
| Fan's | run2 | 2.75 | 604.34 | 1372.24 | 415.93 | 12 % (6/50) |
| Fan's | run3 (2022 parameters) | 2.93 | 379.98 | 468.66 | 77.65 | 28 % (7/25) |

All four runs print `RESULT: FAIL`, always and only because of criterion 2.

Failures:

| Run | Planner | Did not reach the goal | Entered an obstacle |
| --- | --- | --- | --- |
| run1 | proposed | 1 | 2 |
| run1 | Fan's | 1 | 38 |
| run2 | proposed | 0 | 2 |
| run2 | Fan's | 3 | 42 (one of them also did not reach the goal) |

- In successful trials the proposed planner covered on average 44 % (run1) and 43 % (run2) of the path on the ground, and
  it always climbed above 1 m to cross the barricade.
- If success meant only reaching the goal, Fan's planner would have 98 % and 94 %, so our collision test matters for
  that row. It makes little difference to the proposed planner (98 % and 100 %).

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/ZJU-FAST-Lab__Terrestrial-Aerial-Navigation.git
cd ZJU-FAST-Lab__Terrestrial-Aerial-Navigation
docker build --progress=plain -t osrr/zju-fast-lab__terrestrial-aerial-navigation:demo .
# short demo, 5 maps per planner
docker run --rm --gpus all osrr/zju-fast-lab__terrestrial-aerial-navigation:demo
# Table I, 50 maps per planner (about 28 minutes); <out> must be writable by the container user
docker run --rm --gpus all -e TRIALS=50 -e OUT=/out -v <out>:/out \
    osrr/zju-fast-lab__terrestrial-aerial-navigation:demo
# 2022 parameters: add  -e "LAUNCH_ARGS=lambda6:=0.005 resolution_astar:=0.3"
# without a GPU (not the paper's setup)
docker run --rm -e SENSING=global -e PLANNERS=proposed \
    osrr/zju-fast-lab__terrestrial-aerial-navigation:demo
```

For a GPU other than the RTX 30xx series, pass `--build-arg CUDA_ARCH=<nn>` to the build.

## Limitations / notes

- The paper's maps are not released and the generator has no usable seed (`std::random_device`), so every trial has a new
  map and the two planners do not share maps. When (8, 0) is within 0.8 m of an obstacle our script moves the goal along
  y (median 1.0 to 1.5 m in runs 1 and 2), so the distance is above 16 m:
  slightly in most trials, and 18.4 m in the worst case (y = 9 m). The paper does not say how it chose goals.
- Why is our integral lower than the paper's? Not confirmed. The parameters may be part of it: with two of the 2022 values
  both planners moved towards the paper (52.4 and 380). Those runs used other random maps and only 25 trials, and they
  do not restore the rest of the 2022 code: b95ee31 also changed the collision threshold in `checkTrajCollision` from 0.1 to 0.
- Fan's planner in this repository executes a colliding primitive when none is free: a colliding primitive gets the score
  1000000 but is still chosen (`planner_manager.cpp:375`, `:464`). This happened in 26 of 50 trials in run1 and 37 of 50
  in run2. The primitive directions also look mirrored in yaw: `sin` is used for x and `cos` for y
  (`planner_manager.cpp:345-354`), so they are centred on -yaw. Whether the version used for the paper did the same is
  unknown, so the baseline row says little about Fan's method itself.
- In run3 two failed trials of the baseline (11 and 22) had diverging accelerations, so its printed mean over all runs is
  about 1e37. They are not in the means above, which cover successful trials.
- Collisions treat the vehicle as a point. The simulator tracks commands perfectly, so nothing here tests the controller.
- Computing times are the planner's own prints, averaged over all successful plans, on an i7-11700KF limited to 3 CPUs and
  shared with other jobs, so they are only indicative.
- Not run: Table II (controller comparison) and the field experiments; both need the vehicle and code that is not here.
- `rviz_plugins` is not built, since no window is opened. The planner prints a boost mutex error when it is shut down;
  it has no effect on the results.
- The container runs as a non-root user.

## Reviewer note (2026-12-22)

- Success counts, means, maxima and standard deviations were recomputed from the per-trial results of runs 1, 2, 3 and CPU: all agree. The integral of one trial was recomputed from its acceleration trace (80.45 against 80.43). The criterion was written before the first run.
- Source checks: `Astar::timeToIndex` has no `return`, and the baseline's primitive directions use `sin` for x and `cos` for y, as described.
- `partial`: the success rate of the proposed planner and the ranking agree with Table I, but its integral does not (about 40 % lower, that is, smoother), nor does the baseline row. The baseline had to be repaired, so its low success rate should not be read as a result about Fan's method.
- Table II and the field experiments are not covered.
