# Terrestrial-Aerial-Navigation (ZJU FAST Lab, RA-L 2022) - replication image, ROS Noetic, headless.
# "Autonomous and Adaptive Navigation for Terrestrial-Aerial Bimodal Vehicles"
#
# The planner maps its surroundings from a depth image rendered with CUDA (local_sensing), so an
# NVIDIA GPU is needed for the paper's setup. CUDA 11.1 is the first version that supports sm_86 (RTX 30xx).
#
# Build (from the repo root):
#   docker build -t tan:demo .
#   other GPUs: --build-arg CUDA_ARCH=75 (RTX 20xx), 86 (RTX 30xx, default)
# Short demo (5 random maps for each planner):
#   docker run --rm --gpus all tan:demo
# Table I of the paper (50 random maps for each planner):
#   docker run --rm --gpus all -e TRIALS=50 tan:demo
#   to keep the logs, maps and trajectories, add -e OUT=/out -v <dir>:/out (<dir> writable by the container user)
# Without a GPU (the planner gets the whole true map instead of depth images, so not the paper's setup):
#   docker run --rm -e SENSING=global -e PLANNERS=proposed tan:demo
# Options: TRIALS, PLANNERS ("proposed fan"), MAX_VEL, MAX_ACC, TIMEOUT, SENSING, OUT, LAUNCH_ARGS (see docker/benchmark.py).
FROM nvidia/cuda:11.1.1-devel-ubuntu20.04

ARG CUDA_ARCH=86
ARG NLOPT_VERSION=2.7.1
# Last upstream commit that still has poly_traj_server, the trajectory server of the baseline planner.
ARG POLY_COMMIT=3602623ff8cb9735c6ece8c25772a3809cb0362e
ENV DEBIAN_FRONTEND=noninteractive

# The NVIDIA apt lists of this image use a rotated key: drop them (CUDA is already installed).
RUN rm -f /etc/apt/sources.list.d/cuda*.list /etc/apt/sources.list.d/nvidia-ml*.list \
    && apt-get update && apt-get install -y --no-install-recommends ca-certificates curl git \
    && curl -fsSL https://raw.githubusercontent.com/ros/rosdistro/master/ros.key \
       -o /usr/share/keyrings/ros-archive-keyring.gpg \
    && echo "deb [signed-by=/usr/share/keyrings/ros-archive-keyring.gpg] http://packages.ros.org/ros/ubuntu focal main" \
       > /etc/apt/sources.list.d/ros1.list \
    && apt-get update && apt-get install -y --no-install-recommends \
       build-essential cmake libarmadillo-dev libeigen3-dev libboost-all-dev \
       python3-numpy python3-scipy \
       ros-noetic-ros-base ros-noetic-cv-bridge ros-noetic-image-transport ros-noetic-pcl-ros \
       ros-noetic-cmake-modules ros-noetic-laser-geometry ros-noetic-tf ros-noetic-dynamic-reconfigure \
       ros-noetic-message-filters ros-noetic-visualization-msgs \
    && rm -rf /var/lib/apt/lists/*

# NLopt from source, as the README asks.
RUN git clone --depth 1 -b v${NLOPT_VERSION} https://github.com/stevengj/nlopt.git /opt/nlopt \
    && cmake -S /opt/nlopt -B /opt/nlopt/build -DCMAKE_BUILD_TYPE=Release -DNLOPT_PYTHON=OFF \
       -DNLOPT_OCTAVE=OFF -DNLOPT_MATLAB=OFF -DNLOPT_GUILE=OFF -DNLOPT_SWIG=OFF \
    && cmake --build /opt/nlopt/build -j3 --target install && ldconfig && rm -rf /opt/nlopt

COPY src/TIE_navigation /catkin_ws/src/TIE_navigation
COPY src/uav_simulator /catkin_ws/src/uav_simulator
# Changes made to the copy only:
#  - CUDA architecture (the README asks the user to edit it);
#  - poly_traj_server restored from the upstream history, for the baseline planner of Table I,
#    with the catkin_package() call it needs so that roslaunch finds the node (issue #3);
#  - Astar::timeToIndex returns its result (the missing return crashes the baseline planner);
#  - no -march=native, so that the image runs on other CPUs, and C++14 in the same two packages.
RUN sed -i "s/^\( *\)-gencode arch=compute_75,code=sm_75;/\1-gencode arch=compute_${CUDA_ARCH},code=sm_${CUDA_ARCH};/" \
       /catkin_ws/src/uav_simulator/local_sensing/CMakeLists.txt \
    && grep -n "^ *-gencode" /catkin_ws/src/uav_simulator/local_sensing/CMakeLists.txt \
    && git clone -q https://github.com/ZJU-FAST-Lab/Terrestrial-Aerial-Navigation.git /opt/tan \
    && git -C /opt/tan checkout -q ${POLY_COMMIT} \
    && cp -r /opt/tan/src/uav_simulator/Utils/poly_traj_server /catkin_ws/src/uav_simulator/Utils/ \
    && rm -rf /opt/tan \
    && sed -i "s/^find_package(Eigen3 REQUIRED)/&\ncatkin_package()/" \
       /catkin_ws/src/uav_simulator/Utils/poly_traj_server/CMakeLists.txt \
    && sed -i "s/^  int idx = floor((time - time_origin_) \* inv_time_resolution_);/&\n  return idx;/" \
       /catkin_ws/src/TIE_navigation/path_searching/src/astar.cpp \
    && grep -n -A1 "int idx = floor((time" /catkin_ws/src/TIE_navigation/path_searching/src/astar.cpp \
    && sed -i "s/-march=native//; s/-std=c++11/-std=c++14/" \
       /catkin_ws/src/uav_simulator/Utils/poly_traj_server/CMakeLists.txt \
       /catkin_ws/src/uav_simulator/Utils/waypoint_generator/CMakeLists.txt
# rviz_plugins is only needed for the RViz window, which the headless demo does not open.
RUN . /opt/ros/noetic/setup.sh && cd /catkin_ws \
    && catkin_make -j3 -DCMAKE_BUILD_TYPE=Release -DCATKIN_BLACKLIST_PACKAGES=rviz_plugins

COPY docker /opt/demo
RUN chmod +x /opt/demo/run_demo.sh && useradd -m -s /bin/bash demo
ENV ROS_MASTER_URI=http://localhost:11311 ROSCONSOLE_STDOUT_LINE_BUFFERED=1 \
    NVIDIA_DRIVER_CAPABILITIES=compute,utility
USER demo
WORKDIR /home/demo
CMD ["/opt/demo/run_demo.sh"]
