Script Changes
==============

## 2026-12-18 v0.10.4

- Added `pimchelp.pimc_path` for the scripts directory of the running Python
  environment. In a Jupyter notebook, use
  `from pimcscripts import pimchelp, pimc_path` to run commands such as
  `%run $pimc_path/pimcplot.py --help` without hardcoding a local path.

## 2026-12-18 v0.10.3

- Restored estimator labels in `pimcplot.py`, `plotbin.py`,
  `plot_scalar_estimator.py`, and `plot_vector_estimator.py` using
  `description.get_desc()`. Updated colormap selection for Matplotlib 3.11
  and scalar formatting for NumPy 2.5.
- Fixed the running mean in `pimcplot.py` to include the first measurement
  after `--skip`. The printed mean and binned uncertainty are unchanged.
- `plotbin.py --scale` now plots each run at its own binning levels. When
  averaging runs of unequal length, `plotbin.py` uses only the levels shared
  by all runs, eliminating zero padding.
- Fixed default legends for multiple scalar files and axis labels for vector
  estimators such as `lineardensity`. Vector subplots now use integer indices
  and the uncertainties for each curve.

## 2026-12-03 v0.10.2

- `clusterinfo.py` now accepts `--partition` as well as a positional partition
  name, so you can reuse the account, partition, and QoS options from a
  `gensubmit.py` or `rsubmit.py` Bash array.
- When ISAAC rejects a wait estimate for a missing project account, the report
  keeps the CPU counts, skips the remaining probes, and shows how to retry.

## 2026-12-03 v0.10.1

- Rewrote the README around a 32-seed ISAAC example covering queue estimates,
  submission, checkpoint restarts, and how to launch runs that never started.
- Added installation instructions and examples for averaging energy, merging
  seeds, and reducing estimators versus temperature.

## 2026-12-03 v0.10.0

- Added `clusterinfo.py PARTITION` to report idle CPUs and compare estimated
  start times for single-core PIMC workers using Slurm's `sbatch --test-only`.
- Use `--workers` and `--walltime` to compare job sizes, and `--account` and
  `--qos` to match your submission. The report highlights the largest CPU-hour
  budget estimated to start within `--within` minutes (default 60).

## 2026-12-03 v0.9.0

- Added `rsubmit.py -c isaac` to generate a Slurm restart script from the
  checkpoint commands in selected PIMC logs. Run `rsubmit.py` once, then
  submit the same restart script with `sbatch` for later allocations.
- Restart submissions use the same allocation options as `gensubmit.py`,
  including `--workers` and `--start-job`. For restarts, job 1 is the first
  line of the generated restart command file.
- Fixed `rsubmit.py --exclude` so excluded PIMC IDs are removed before the
  restart commands are numbered.

## 2026-12-03 v0.8.0

- Added `gensubmit.py -c isaac` for ISAAC-NG Open. It generates a command file
  and one Slurm batch script that runs the sweep with GNU Parallel and `srun`.
  Set the allocation with `--partition`, `--qos`, `--account`, and `--walltime`.
- By default, the script requests one worker per selected command. Use
  `--workers N` to cap concurrency and start the next run when a worker frees up.
- Use `--start-job N` to begin at line N of the full command file, counting
  from 1. Each run keeps its original seed and parameters.

## 2026-01-15 v0.7.1
- Fixed header (comment) counting bug
 
## 2026-01-15 v0.7.0
- Refactored code and added a `description.py` module which now more safely
  houses static pimc description data. 

## 2026-01-12 v0.6.5
- Fixed small bug in `merge.py` related to counting bins in cumulative averages

## 2025-12-10 v0.6.3
- Fixed a small bug in `reduce-one.py` related to axis labels for pcycle

## 2025-12-08 v0.6.2
- Fixed a small bug in `reduce-one.py` related to axis labels for planeaveVext

## 2025-11-01 v0.6.1
- Updated `PIMCResults` to have a convenience method `.epdata_byval()` aiding the extraction of 
  data for reduced vector estimators

## 2025-11-01 v0.6.0
- Updated `merge.py` to use pandas.read_csv() for faster large file management

## 2025-11-01 v0.5.0
- Updated `merge.py` to use subprocess for line counting
- This massively increases performance for large files

## 2025-10-30 v0.4.10
- Fixed a bug in `rsubmit.py`

## 2025-10-30 v0.4.9
- Stripped absolute path to pimc.e executable from `rsubmit.py` to avoid issues

## 2025-10-30 v0.4.8
- Fixed a bug in the header of `rsubmit.py`

## 2025-10-27 v0.4.7
- Removed some old code related to ssf/ssfq

## 2024-08-27 v0.4.5
- fixed a bug in pimchelp when reading parameters from a file

## 2024-08-20 v0.4.4
- Updated `merge.py` to deal with possibly empty/corrupt files upon open

## 2024-08-20 v0.4.3
- Modification to `reduce-one.py` to allow for weighted averages and standard
  errors when merging over different seeds.

## 2024-08-18 v0.42
- Modification to `merge.py` to allow for pre-averaging of seeds using the
  `--seed` cmdline argument.

## 2023-12-19
- Added considerable functionality to use multiple estimators and multiple
  values.  Useful for comparing two different measurements of the same
  estimator.
- Updated pimcave.py to take a single estimator

## 2023-11-15
- Updated merge.py to use less memory for cumulative estimators

## 2023-4-23
- Added parallel to gensubmit.py and rsubmit.py to run parallel tasks on the cluster easier

## 2022-01-10 
- Updated reduce-one.py to deal with "average" estimators

## 2021-12-29
- Added custom output labels to merge.py

## 2021-12-17 
- Adding ssfq files to merge.py

## 2021-12-13 0.3.3
- Added some LJ log parameters to parameter map

## 2021-12-12 0.3.2
- Added a q-resolved `ssfq` to reduce-one

## 2021-12-06 0.3.1
- added static structure factor (`ssf`) to reduce-one

## 2021-08-25
- Bugfix in `pimchelp.get_pimcid()` which only shows up when the chemical
  potential is negative
