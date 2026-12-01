# C++ reference

The user-facing part of the C++ library, in namespace `cptp`. Build a
`Problem` with `io::load` or through `Model`'s setters, and call
`Model::solve`. Its options are `SolverOptions`, a
`std::vector<std::pair<std::string, std::string>>` of the `(key, value)` pairs
listed in [Options](options.md).

## Using it from CMake

The library is source-only: there are no install rules and no
`find_package` support. Build it inside your project, with `FetchContent` or
`add_subdirectory`, and link the target `cptp`, which brings the include root
(`src/`) and the patched HiGHS along:

```cmake
cmake_minimum_required(VERSION 3.25)
project(app LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)  # cptp's headers need it
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CPTP_BUILD_TESTS OFF CACHE BOOL "" FORCE)  # else it fetches Catch2

include(FetchContent)
FetchContent_Declare(cptp
    GIT_REPOSITORY https://github.com/spoorendonk/cptp.git
    GIT_TAG        main)  # a tag or a commit pins it
FetchContent_MakeAvailable(cptp)

add_executable(app main.cpp)
target_link_libraries(app PRIVATE cptp)
```

With a clone (or a git submodule) in your source tree, `add_subdirectory(cptp)`
replaces the `FetchContent` lines. The first configure clones HiGHS and
patches it, so it needs network access. With no build type set, the build
becomes a Release one, compiled with `-march=native` and so tied to the CPU it
was built on; `RelWithDebInfo` leaves the flag out
([Building](quickref.md#building)).

Your project must not declare a `highs` of its own with `FetchContent`, or
define a `highs` target, before cptp: FetchContent keeps the first
declaration, without cptp's patch, and the build fails. To call HiGHS
directly, use the one cptp brings.

It also sets cache variables for the whole build, some of them yours:
`BUILD_TESTING`, `BUILD_SHARED_LIBS`, `BUILD_EXAMPLES` and `PDLP` are forced
`OFF`, and `HIGHS_NO_DEFAULT_THREADS` `ON`, so a HiGHS you call yourself, with
`threads` at 0, starts its scheduler with one thread. A project that tests
`BUILD_TESTING` after `FetchContent_MakeAvailable(cptp)` should set it again
first, as cptp's own build does.

A complete `main.cpp`:

```cpp
#include <iostream>

#include "core/io.h"
#include "model/model.h"

int main() {
    cptp::Model model;
    model.set_problem(cptp::io::load("tests/data/tiny4.txt"));
    auto result = model.solve({{"time_limit", "60"}, {"output_flag", "false"}});
    if (!result.has_solution()) {
        return 1;
    }
    std::cout << "objective " << result.objective << ", tour";
    for (auto node : result.tour) {
        std::cout << ' ' << node;
    }
    std::cout << '\n';  // objective -11, tour 0 1 2 0
}
```

Run it from the clone, whose `tests/data/tiny4.txt` it reads.

## Model

```{doxygenclass} cptp::Model
```

```{doxygenstruct} cptp::Resource
```

## Problem

```{doxygenclass} cptp::Problem
```

```{doxygenstruct} cptp::Edge
```

## Results

```{doxygenstruct} cptp::SolveResult
```

```{doxygenstruct} cptp::SeparatorStats
```

## Loading instances

```{doxygennamespace} cptp::io
:content-only:
```
