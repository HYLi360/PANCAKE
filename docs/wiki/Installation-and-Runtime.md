# Installation and Runtime

## Requirements

| Component | Requirement | Notes |
| --- | --- | --- |
| Python | `>= 3.10` | Development baselines use CPython 3.14; source build targets CPython via `setup.py` |
| Build backend | `setuptools>=68`, `Cython>=3.0` | Declared in `pyproject.toml` build-system; fetched automatically during isolated builds |
| C compiler | A working C compiler (`gcc` or `clang`) | Compiles `pancake/coll/_powercoll.pyx` and `pancake/ks/_ng86.pyx` |
| Python dependencies | `numpy>=1.26`, `pandas>=2.1`, `polars>=1.0`, `rich>=13`, `matplotlib>=3.8`, `scipy>=1.15.3` | Installed from `pyproject.toml` dependencies |
| DIAMOND binary | External `diamond` executable | Required only for `pancake diamond`; not bundled as a Python dependency. Verified here with DIAMOND 2.2.5 |
| Dev dependencies (optional) | `pytest>=8`, `pytest-timeout>=2` | Needed to run `tests/` |

PANCAKE also keeps a pure-Python collinearity fallback in the source tree, but normal installation should build the Cython extensions for speed. Always use the interpreter or virtual environment in which `pancake` was installed when invoking scripts or pytest.

## Install

### Recommended development install (`uv`)

```bash
uv venv
uv pip install -e . --group dev
```

Activate the environment or call `.venv/bin/pancake` / `.venv/bin/python` explicitly.

### Standard pip / virtualenv install

```bash
python -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -e .            # editable
# or, for a non-editable package install:
.venv/bin/python -m pip install .
```

For a source-tree build without installation, `python setup.py build_ext --inplace` builds the two extensions in place. `pip install .` and `python -m build` package only the `pancake` Python package and its HTML report templates; `benchmarks/` is a repository evaluation suite, not an installed package module.

### Check external binaries

```bash
diamond version
which diamond
```

If DIAMOND is installed at a non-standard location, pass `--diamond-bin /path/to/diamond` to `pancake diamond` (or adjust `PATH`).

## Verify Installation

```bash
pancake --help
pancake multigenome --help
.venv/bin/python -c "import pancake; print(pancake.__version__)"
```

There is **no** `pancake --version` flag; read `pancake.__version__` or `pyproject.toml` (`version = "1.0.0"`).

Run the automated test suite with the virtualenv interpreter:

```bash
.venv/bin/python -m pytest tests -q
```

For a fast functional preview with no external genome downloads, follow [Quickstart: Closed Loop](Quickstart-Closed-Loop.md) or run the closed-loop simulation harness directly:

```bash
.venv/bin/python benchmarks/scripts/closed_loop_sim.py --report /tmp/pancake_closed_loop_check.json
```

It exercises `sim -> mockblast -> coll -> multigenome -> contiguous -> evaluate` locally with deterministic seeds and strict truth-channel isolation.

## Threads and Concurrency

PANCAKE exposes two different kinds of parallelism; do not confuse them:

1. **Process-wide worker threads (`-t` / `--threads` or `PANCAKE_THREADS`)**
   - Resolution order (from `pancake/runtime.py` and `pancake/cli.py`):
     1. Explicit `-t` / `--threads` on the CLI command line (accepted either before or after the subcommand name).
     2. Process-wide Python API setting (`set_threads` / `use_threads`).
     3. Environment variable `PANCAKE_THREADS`.
     4. Default `min(4, available_cpus())`.
   - `-t 0` means all CPUs usable by the process, respecting Linux CPU affinity (`sched_getaffinity`). Negative values are rejected.
   - This governs internal parallel stages such as `pancake ks` batch estimation.

2. **DIAMOND subprocess pool (`pancake diamond --workers W --threads-per-worker T`)**
   - `--workers` is the number of concurrent DIAMOND target-batch processes.
   - `--threads-per-worker` is the `--threads` budget inside each DIAMOND process.
   - Total simultaneous DIAMOND CPU threads is approximately `workers * threads_per_worker`. Budget it explicitly against machine cores and RAM: e.g. on a 16-thread host, `--workers 4 --threads-per-worker 4` (16 threads) or `--workers 2 --threads-per-worker 8`.
   - If `--workers` or `--threads-per-worker` is omitted, both are derived automatically from the global `-t`/`--threads` budget.
   - Each DIAMOND process also needs RAM for its target database and hit buffers; reduce `--workers` on memory-tight nodes rather than oversubscribing CPU threads.

For pairwise `pancake coll` runs, each invocation is a separate process. Parallelize across pairs externally with `xargs -P` (see [Real-Panel Pipeline](Real-Panel-Pipeline.md)); each `coll` process is typically modest in memory compared with DIAMOND or large `multigenome` runs.

## Verbosity and Logging

`-v` (`--verbose`) prints diagnostics to stderr and can be stacked:

| Flag | Typical output |
| --- | --- |
| (default) | Stage result lines and output paths on stdout; compact JSON summaries for `report` subcommands |
| `-v` | Stage summaries and timings |
| `-vv` | Stage counters, block/atom/backbone round statistics, and peak RSS samples |
| `-vvv` | Per-pair, per-file, and trace-level detail |

Verbose diagnostics go to stderr, so redirecting stdout (for example `> summary.json` on `report` commands) does not mix human log text into stdout payloads unless you deliberately merge streams.

## Next Steps

- Prepare inputs and check label/ID conventions: [Inputs and Conventions](Inputs-and-Conventions.md)
- Run a complete verified simulation without external data: [Quickstart: Closed Loop](Quickstart-Closed-Loop.md)
