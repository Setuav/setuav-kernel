# AGENTS.md

Operating instructions for coding agents working on `setuav-kernel`. Keep this file short and concrete.

## Core Rules

1. **Think before coding.**
   - State assumptions out loud before editing.
   - For trivial, unambiguous tasks (typo, local rename, single obvious fix), state a 1-sentence plan and proceed.
   - For non-trivial, multi-file, or ambiguous tasks, **stop before editing** and present this 5-line plan, then wait for approval:
     - **Goal:** 1 sentence
     - **Assumptions / Questions:** explicit assumptions or blockers
     - **Non-Goals:** what will not be touched
     - **Steps:** 2–5 short steps
     - **Verification:** command or check proving done
   - Once approved, complete implementation and verification end-to-end without pausing unless blocked.

2. **Simplicity first.**
   - Write the minimum code that solves the stated problem.
   - No unrequested features, speculative abstractions, or "for future extensibility" hooks.

3. **Surgical changes.**
   - Every changed line must trace directly to the request.
   - Do not refactor, reformat, or "improve" adjacent code or comments you weren't asked to touch.
   - Clean up only unused code/imports created by your own changes.

4. **Goal-driven execution.**
   - Define verifiable success criteria before editing (test, repro script, or check).
   - Run the check and read the output before reporting done. Plausibility is not correctness.

## Communication & Honesty

- **No filler, no flattery.** Skip openers like "Great question" or "You're absolutely right." Start with the answer or action.
- **Disagree when wrong.** If a premise, design, or constraint is flawed, push back before implementing.
- **Never fabricate.** Do not guess file paths, APIs, symbols, or test results. Read the file, run the command, or say "I don't know."

## Project Context

- **Stack:** C++20, CMake 3.24+ (`CMakePresets.json`, Ninja), Catch2 v3, `clang-format`; Python 3.12+ bindings via `nanobind` + `scikit-build-core` (`uv`); validation with `pytest` and `rhino3dm` (OpenNURBS).
- **Commands:**
  - Build & Test (C++, ASan/UBSan): `cmake --preset dev-asan && cmake --build --preset dev-asan && ctest --preset dev-asan --output-on-failure`
  - Test (single C++): `ctest --preset dev-asan -R <regex> --output-on-failure`
  - Test (Python + OpenNURBS oracle): `uv sync --group dev && uv run pytest`
  - Format check: `clang-format --dry-run --Werror` on `include/`, `src/`, `bindings/`, `tests/`
- **Layout:** Headers: `include/setuav/` (`core/`, `airframe/`) | Source: `src/` (`core/`, `airframe/`) | Bindings: `bindings/` (`python/`, `adapters/`) | Tests: `tests/` (`cpp/`, `oracle/`, `conformance/`) | CI: `.github/workflows/ci.yml`
- **Do not modify:** generated build/output directories (`build/`, `out/`, `dist/`, `.venv/`).
- **Conventions:**
  - Keep `setuav::core` strictly general-purpose and zero external dependencies — no aerospace/airframe domain types, UI, Python, OCCT, or Manifold dependencies; place UAV geometry builders in `setuav::airframe`.
  - Keep `core` and `airframe` exception-free (`Result` / `Error` return values) so the C++/Python boundary remains deterministic.
  - Keep canonical outer geometry analytical (NURBS curves/surfaces + versioned binary/JSON OML contract); do not implement general B-Rep booleans, shelling, or STEP writers inside `setuav-kernel` (those live in downstream CAD tools and Manifold).
  - Add an operation to `core` only together with the first airframe shape that needs it.
  - Never name closed-source Setuav projects in this repository (code, docs, commits, issues).
  - Verify mathematical properties (continuity, analytical normals, scale invariance, degenerate edge cases) with Catch2 unit tests and `rhino3dm` (OpenNURBS) oracle tests.

## Project Learnings

Append a concrete one-line rule when corrected (`Always/Never X for Y`). Prune rules that no longer prevent real mistakes. Keep the full file under 120 lines.

- Never choose a limit or a tolerance in the code or a test by feel. It is a result of mathematics (name the source beside it), the precision of `double` (only through `Rounding` in `src/core/rounding.h`, with the operations counted) or a value of the contract; if it is none of these, ask.
