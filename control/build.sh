#!/bin/sh
# Build without CMake: warnings are errors, address and undefined-behaviour sanitizers on the test binary.
set -e; cd "$(dirname "$0")"; mkdir -p build; W="-std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude"; L="src/kinematics.cpp src/dynamics.cpp src/trajectory.cpp src/collision.cpp src/controller.cpp"
clang++ $W -O2 -o build/test_core test/test_core.cpp $L; clang++ $W -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -o build/test_san test/test_core.cpp $L; clang++ $W -O2 -shared -fPIC -o build/libkr12.dylib src/capi.cpp $L; clang++ $W -O2 -shared -fPIC -DKR12_JERK_TIME=0.08 -o build/libkr12_j08.dylib src/capi.cpp $L
clang++ $W -Itwincat -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -o build/test_adapter test/test_adapter.cpp $L
clang++ $W -Itwincat -O1 -g -fsanitize=thread -o build/test_adapter_tsan test/test_adapter.cpp $L
