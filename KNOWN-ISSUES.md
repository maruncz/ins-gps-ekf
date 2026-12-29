# KNOWN-ISSUES.md

Work queue of known defects and limitations. Current state only — fix entries as they are addressed.
Format: severity · path:line · symptom → fix direction. Severity: HIGH / MED / LOW.

## Correctness

- HIGH · `src/Tracking.cpp:10` vs `src/EKF.cpp:20` · The "No forced dt set" error can never print: `Tracking` fetches `spdlog::get("ekf_ins_logger")` but `EKF` never registers that logger. → `spdlog::register_logger()` in the `EKF` ctor, or inject the logger into `Tracking`.
- HIGH · `src/Tracking.cpp:56-61` · IMU updates are silently dropped unless `setForcedDt()` was called; the README usage example (`README.md:343-380`) never calls it, so the printed example integrates nothing. → Document + example must call `setForcedDt()`; consider a dt constructor parameter.
- MED · `src/EKF.cpp:26-28` + `:61` · If spdlog init throws, `logger_` stays null and the unguarded `logger_->warn` dereferences null. → Guard `logger_` or abort on init failure instead of swallowing the exception.

## Consumer hazards

- MED · `include/EigenFmt.h:5` · Includes `<fmt/format.h>` but CMake never links `fmt::fmt`; compiles only when the system spdlog uses external fmt. → `find_package(fmt)` + `target_link_libraries(... fmt::fmt)`, or drop EigenFmt.
- MED · `src/EKF.cpp:16` · Constructor side effect: rotating `ekf_ins.log` (5 MB × 3, trace level) written into the consumer's CWD. → Make the file sink optional/configurable via the consumer.
- MED · `CMakeLists.txt:9-13` · `file(GLOB)` without `CONFIGURE_DEPENDS`: new sources are silently not built until re-configure. → List sources explicitly or add `CONFIGURE_DEPENDS`.
- LOW · `CMakeLists.txt` · No `VERSION`, no tags, no install/export rules — `add_subdirectory` is the only supported consumption. → Add project VERSION and install/export rules if FetchContent alternatives are needed.
- LOW · `CMakeLists.txt:6-7` · Eigen and spdlog unpinned in `find_package`. → Document minimum versions or pin.

## Documentation drift

- MED · `README.md:156` · Claims `P⁺ = (I − K H) P⁻`; code uses Joseph form (`src/EKF.cpp:353-369`, `:480-493`). → Update the formula.
- MED · `README.md:164` · Claims `T = (I − [ε×]) T_INS`; code uses Rodrigues `exp(−[ε×])` (`src/EKF.cpp:385`, `:509`). → Update the formula.
- LOW · `README.md:265` · Says `start()` "resets the clock"; no clock exists (wall-clock dt removed in commit `1eb3e66`). → Rewrite the entry.
- LOW · `README.md:130`, `:239` · Show `+ Q`; actual propagation is `+ Q·dt` (`src/ErrorStateCovariance.cpp:72`). → Add the dt factor.
- MED · `README.md:388`, `:399` · Require Boost; no Boost anywhere in code or CMake. → Drop Boost from the dependencies section.
- LOW · `README.md:389` · Says spdlog is "bundled in `3rdparty/`"; `3rdparty/` was deleted, deps are system packages. → Update the dependencies section.
- MED · README API table · Omits `setForcedDt`, `setCovarianceDt`, `setInitialCovariance`, `setVelocityThreshold` entirely. → Document all setters.
- LOW · `README.md:337` · Documents `fromENUtoNED`, which has 0 uses. → Drop from docs.
- HIGH · `EKF_COMPARISON_REPORT.md` · 724 lines dated 2026-05-26 describing pre-fix behavior: `:279` and `:35` state this repo does NOT use Joseph form (false today); §7.4 `:359` claims zero-init P, §7.8 `:427` claims a single chi-square gate, §7.10 `:463` describes Euler-angle correction — all superseded. → Prune/rewrite to current state (docs describe current state only).
- LOW · `src/EKF.cpp:46`, `src/ErrorStateCovariance.cpp:32` · Comments reference the consumer's `doc/tuning.md`, which does not exist here; consumer-only `--diag` / `imudp::detail::*` references also appear in `include/EKF.h:17,47,63,143`. → Rewrite comments in repo-local terms.

## Structure

- MED · `src/EKF.cpp:164-414` · `updateWithGPSMeasurements` is 251 lines; `updatePartialState` (`:415-535`) is 121. → Extract gate / correction-apply / reset helpers.
- MED · `src/EKF.cpp:353-369` vs `:480-493` · Joseph update + Rodrigues + tracker reset + cache update duplicated between the joint and partial paths; azimuth heuristic duplicated (`:332-354` vs `:459-478`); finiteness gate duplicated (`:108-117` vs `:243-252`). → One shared correction path.
- LOW · `include/Utils.h:28-42`, `:59-66`, `:67-74` · Dead code, 0 uses: `constrainAngleDegree`, `degreeToRadian`, `radianToDegree`, `toRotationMatrix`, `fromENUtoNED`. → Delete.
- LOW · `include/EKF.h:169-175` · Getters non-const because `state_mutex_` (`:235`) is not `mutable`; `lastGpsUpdateKind()` (`:124`) non-const while sibling getters are const (`:139-152`); nothing `noexcept`; Eigen params passed by value (`:91`, `:182`). → Make getters const/`noexcept`, take const-refs.
- LOW · `include/Tracking.h:19` + `src/EKF.cpp:395-399`, `:517-521`, `:602` · `friend class EKF` plus direct reaches into `tracker_->error_state_ptr_->…` / `navigation_state_ptr_->…` / `error_state_covariance_ptr_->…`. → Narrow the `Tracking` API.
- LOW · `include/EKF.h:237`, `include/ErrorState.h:50` · Magic numbers: `velocity_threshold_ = 5.0`, `acceleration_threshold_ = 0.2`; default Q/R/P0 diagonals hardcoded (`src/EKF.cpp:43-58`, `src/ErrorStateCovariance.cpp:41-43`). → Named constants + documentation.
- LOW · `include/NavigationState.h:28`, `src/NavigationState.cpp:34` · Stale TODOs ("can be more precise") on gravity model and integration. → Implement or resolve.

## Missing infrastructure

- HIGH · repo · No test suite, no CI, no LICENSE — a fork of third-party code with 15 local commits over `upstream/master`. → Add tests (the consumer's `ctest` covers integration), CI, and a license.
- LOW · `master`/`develop` · Both stranded at `6659391` (== `origin/master`), 14 commits behind `feature/algo-fixes`. → Fast-forward once the feature branch settles.
