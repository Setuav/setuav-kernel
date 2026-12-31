# Contributing

Bug reports, fixes, documentation and ideas are welcome.

## Report a bug or suggest an idea

Open an [issue](https://github.com/Setuav/setuav-kernel/issues). For a bug, mention your operating system and the version (`setuav_kernel.__version__`), and add a short script or a `.soml` file that shows it.

## Make a change

1. Fork the repository and create a branch from `dev`.
2. Make your change and check it. This needs a C++20 compiler, CMake 3.24 or newer, Ninja and [uv](https://docs.astral.sh/uv/):

   ```bash
   uvx clang-format@21.1.8 -i $(git ls-files '*.h' '*.cpp')
   cmake --preset dev-asan && cmake --build --preset dev-asan
   ctest --preset dev-asan --output-on-failure
   uv sync --group dev && uv run pytest
   ```

3. Open a pull request against `dev` and describe what it changes and why. CI runs the same checks.

For a new operation or a change of the file, open an issue first.

## What to keep to

- `src/core` knows nothing of aircraft and depends on nothing. What is about aircraft goes to `src/airframe`.
- Neither throws: what can fail returns a `Result`.
- No tolerance is chosen by feel. It comes from mathematics, from the precision of `double` (`src/core/rounding.h`) or from [OML_CONTRACT.md](OML_CONTRACT.md), and the code says which.
- Solids, booleans and STEP files are the work of a CAD kernel.
