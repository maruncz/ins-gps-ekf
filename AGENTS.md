# AGENTS.md — ins-gps-ekf

Standalone error-state INS/GPS EKF, built as static lib `libEKF-INS.a`; consumed via FetchContent by `/home/martin/c/dashcam-imu`.
- Remotes: `origin` = maruncz/ins-gps-ekf (fork), `upstream` = orsalmon/ins-gps-ekf.
- Working branch: `feature/algo-fixes` (14 commits ahead of `master`/`develop`, 15 ahead of `upstream/master`).

## Build
- `cmake -S . -B build -G Ninja && cmake --build build` from this directory.
- Deps are **system packages**, unpinned: `find_package(Eigen3 3.3 REQUIRED)`, `find_package(spdlog CONFIG REQUIRED)` — no FetchContent here.
- C++ standard here is **17** (`CMakeLists.txt`) — the consuming monorepo mandates C++23.

## Verification
- **No test suite exists in this repo.** API reference: `README.md` §API.
- Verify changes via the consumer repo: `/home/martin/c/dashcam-imu` → `ctest --test-dir build`.

## Format / lint
- Format ONLY changed lines: `git clang-format` — never `clang-format -i <file>` (reformats the whole file; existing style must survive until touched).
- Lint: `clang-tidy -p build <file>`; `.clang-format` / `.clang-tidy` here are verbatim copies of the consumer monorepo's configs.

## Silent-failure gotchas
- `EKF::setForcedDt()` unset → every IMU update is silently skipped (`src/Tracking.cpp:56-61`); the error log that would say so never prints — `Tracking` fetches `spdlog::get("ekf_ins_logger")` (`src/Tracking.cpp:10`) while `EKF` builds its logger with `make_unique<spdlog::logger>` and never registers it (`src/EKF.cpp:20`).
- The `EKF` constructor writes `ekf_ins.log` (rotating, 5 MB × 3, trace level) into the current working directory (`src/EKF.cpp:16`).
- If spdlog init throws, `logger_` stays null and later `logger_->warn` dereferences it (`src/EKF.cpp:26-28` vs `:61`).
- `file(GLOB)` without `CONFIGURE_DEPENDS` (`CMakeLists.txt:9-13`): new sources are silently not built until re-configure.
- `include/EigenFmt.h:5` includes `<fmt/format.h>` but CMake never links `fmt::fmt` — builds only when system spdlog uses external fmt.

## Docs
- Known defects and limitations live in `KNOWN-ISSUES.md` — the work queue to fix them.

## Cross-repo rules
- Do not reference consumer-only artifacts (`doc/tuning.md`, the `--diag` sidecar, `imudp::detail::*`) — they do not exist in this repo; stale comments still do (see `KNOWN-ISSUES.md`).
