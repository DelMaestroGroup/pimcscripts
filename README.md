# pimcscripts

Python tools for running independent path integral Monte Carlo simulations and
analyzing their output. The simulation executables, `pimc.e` and `pigs.e`, are
built separately from the [Del Maestro group PIMC code](https://github.com/DelMaestroGroup/pimc).

## Install

Install or update the scripts in your active Python environment.

```bash
python -m pip install --upgrade git+https://github.com/DelMaestroGroup/pimcscripts.git
```

From a local checkout, use `python -m pip install .` instead. Each installed
command has a `--help` option.

## Run a seed sweep on ISAAC

Work in the simulation directory containing `./pimc.e`. The batch scripts
use Slurm and expect GNU Parallel (`parallel`) on your job's `PATH`. The
examples use the `campus` partition and QoS. Set `ACCOUNT` to your ISAAC
project account, and substitute your condo's partition and QoS when appropriate.

**Check the queue.** On a login node, `clusterinfo.py campus` shows idle CPUs.
For wait estimates on ISAAC, pass the same account and QoS you will use to
submit. The partition can be given by name or with `--partition`, so you can
reuse the same Bash array of Slurm options. This example compares two sizes
for a full-day run and highlights the largest CPU-hour budget expected to
start within two hours.

```bash
CAMPUS=(--partition=campus --account="$ACCOUNT" --qos=campus)
clusterinfo.py "${CAMPUS[@]}" --workers 16 32 --walltime 24:00:00 --within 120
```

**Generate the first submission.** Save these two lines as `helium.in` for a
32-seed helium run. The first line holds the fixed PIMC arguments. The second
varies the process number (`-p`) from 1 through 32, in steps of 1.

```text
-T 5 -N 16 -n 0.02198 -t 0.01 -M 8 -C 1.0 -I aziz -X free -E 10000 -S 10000 -l 7 -u 0.02 --relax
p 1:32:1
```

```bash
gensubmit.py -c isaac --partition campus --qos campus --account "$ACCOUNT" -W 24:00:00 helium.in
```

Run the `sbatch` command it prints from the same directory. By default this
requests **one Slurm job with 32 single-core workers**. Use `--workers 16` to
run up to 16 simulations at once. Each time one exits, the next command can
start within the allocation's remaining walltime.

For a temperature sweep, remove `-T 5` from the fixed line and replace the
seed line with `T 1.0 2.0 5.0`. If several parameters vary, give them the
same number of values. The generator pairs values by position.

**Continue from checkpoints.** After the allocation ends, run the following
from the simulation directory. `rsubmit.py` reads the restart commands and
checkpoint IDs from the logs in `OUTPUT/`.

```bash
rsubmit.py -c isaac --partition campus --qos campus --account "$ACCOUNT" -W 24:00:00 OUTPUT/
sbatch rsubmit-isaac-pimc.sh
```

For later allocations, repeat the same `sbatch` command to continue those
runs from their latest checkpoints. For simulations that **never started**,
use `gensubmit.py --start-job N` with your original input and allocation
options. `N` is the first line to run in the full command file, counting from 1.

## Analyze output

These examples use grand-canonical output. For canonical runs, use the
`ce-` file prefix and pass `--canonical` to `rsubmit.py`, `merge.py`, and
`reduce-one.py`.

| Task | Example |
| --- | --- |
| Print the mean and uncertainty of the energy column for each run | `pimcave.py -e E OUTPUT/gce-estimator-*.dat` |
| Merge independent seeds at the same physical parameters into `OUTPUT/MERGED/` | `(cd OUTPUT && merge.py)` |
| Write scalar estimators and uncertainties versus temperature to `OUTPUT/estimator-T-reduce.dat` | `reduce-one.py -r T -e estimator OUTPUT/` |

See the [script directory](bin/) for other tools and the [changelog](changelog.md)
for release notes.
