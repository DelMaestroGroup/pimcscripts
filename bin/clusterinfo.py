#!/usr/bin/env python3
"""Report idle CPUs and compare predicted start times for serial PIMC workers."""

import argparse
from datetime import datetime
import os
import re
import subprocess
import sys
from typing import NamedTuple


class Node(NamedTuple):
    name: str
    allocated: int
    idle: int
    other: int
    total: int


def slurm(*command):
    """Run a Slurm query. sbatch writes its test-only prediction to stderr."""
    env = dict(os.environ, LC_ALL='C', SLURM_TIME_FORMAT='%Y-%m-%dT%H:%M:%S%z')
    try:
        result = subprocess.run(command, capture_output=True, text=True,
                                env=env, timeout=20)
    except FileNotFoundError:
        raise RuntimeError(f'{command[0]} was not found on PATH')
    except subprocess.TimeoutExpired:
        raise RuntimeError(f'{command[0]} timed out after 20 seconds')
    if result.returncode:
        raise RuntimeError((result.stderr or result.stdout).strip()
                           or f'{command[0]} exited with status {result.returncode}')
    return result


def duration(value):
    """Parse Slurm minutes, MM:SS, HH:MM:SS, or days-hours[:minutes[:seconds]]."""
    if not re.fullmatch(r'\d+(?:-\d+)?(?::\d+){0,2}', value):
        raise argparse.ArgumentTypeError(f'invalid Slurm walltime: {value}')
    days, dash, clock = value.rpartition('-')
    parts = [int(part) for part in clock.split(':')]
    if dash:
        hours, minutes, seconds = (parts + [0, 0])[:3]
    elif len(parts) == 1:
        hours, minutes, seconds = 0, parts[0], 0
    else:
        hours, minutes, seconds = ([0] + parts)[-3:]
    total = int(days or 0) * 86400 + hours * 3600 + minutes * 60 + seconds
    if total == 0:
        raise argparse.ArgumentTypeError('choose a positive walltime')
    # Slurm rounds requested walltimes up to the next whole minute.
    return (total + 59) // 60 * 60


def walltime(seconds):
    hours, remainder = divmod(seconds, 3600)
    return f'{hours:02}:{remainder // 60:02}:00'


def wait_time(seconds):
    if seconds <= 0:
        return 'now'
    if seconds < 60:
        return '<1m'
    hours, minutes = divmod(int(seconds) // 60, 60)
    if hours >= 24:
        return f'{hours // 24}d {hours % 24}h'
    return f'{hours}h {minutes}m' if hours else f'{minutes}m'


def partition_cpus(partition):
    result = slurm('sinfo', '--local', '--noheader', '--Node',
                   f'--partition={partition}', '--format=%N|%a|%l|%C')
    nodes = []
    for line in result.stdout.splitlines():
        if not line.strip():
            continue
        try:
            name, state, limit, counts = line.strip().split('|')
            allocated, idle, other, total = map(int, counts.split('/'))
        except ValueError:
            raise RuntimeError(f'unexpected sinfo output: {line}')
        nodes.append(Node(name, allocated, idle, other, total))
    if not nodes:
        raise RuntimeError(f'no visible nodes in partition {partition!r}')
    return state.strip(), limit.strip(), nodes


def account_and_qos(partition, account, qos):
    """Prefer requested values, then sbatch environment, then a unique allowed value."""
    account = account or os.getenv('SBATCH_ACCOUNT')
    qos = qos or os.getenv('SBATCH_QOS')
    if not (account and qos):
        try:
            config = slurm('scontrol', '--oneliner', 'show', 'partition', partition).stdout
        except RuntimeError:
            return account, qos  # sbatch can still use the user's Slurm defaults.
        fields = dict(word.split('=', 1) for word in config.split() if '=' in word)

        def only_allowed(key):
            value = fields.get(key, '')
            if value.upper() not in ('', 'ALL', 'N/A', '(NULL)') and ',' not in value:
                return value

        account = account or only_allowed('AllowAccounts')
        qos = qos or only_allowed('AllowQos')
    return account, qos


def estimated_start(partition, workers, seconds, account, qos):
    command = ['sbatch', '--test-only', f'--partition={partition}',
               f'--ntasks={workers}', '--cpus-per-task=1', '--ntasks-per-core=1',
               f'--time={walltime(seconds)}', '--wrap=true']
    if account:
        command.append(f'--account={account}')
    if qos:
        command.append(f'--qos={qos}')
    result = slurm(*command)
    output = (result.stdout + '\n' + result.stderr).strip()
    match = re.search(r'\bJob \d+ to start at (\S+)', output)
    if match:
        try:
            # Older clients may return local time without the requested UTC offset.
            stamp = match[1]
            fmt = '%Y-%m-%dT%H:%M:%S' if len(stamp) == 19 else '%Y-%m-%dT%H:%M:%S%z'
            return datetime.strptime(stamp, fmt).astimezone()
        except ValueError:
            raise RuntimeError(f'Slurm returned start time {match[1]!r}')
    raise RuntimeError(output or 'Slurm returned no start estimate')


def report(args):
    state, limit, nodes = partition_cpus(args.partition)
    allocated = sum(node.allocated for node in nodes)
    idle = sum(node.idle for node in nodes)
    other = sum(node.other for node in nodes)
    total = sum(node.total for node in nodes)
    idle_nodes = [node for node in nodes if node.idle]
    print(f'{args.partition}  |  {state}  |  {datetime.now():%Y-%m-%d %H:%M} local')
    print(f'CPUs   {idle:,} idle / {total:,} total   ({allocated:,} allocated, {other:,} other)')
    print(f'Nodes  {len(idle_nodes)} of {len(nodes)} with idle CPUs', end='')
    if idle_nodes:
        largest = max(idle_nodes, key=lambda node: node.idle)
        print(f'   (most on one node: {largest.idle} on {largest.name})', end='')
    print(f'\nPartition walltime limit: {limit}')
    if state.lower() != 'up' or not total:
        print('Start estimates skipped because this partition is unavailable.')
        return

    max_time = None if limit.lower() in ('infinite', 'unlimited') else duration(limit)
    workers = args.workers or [min(n, total) for n in (1, 16, 64)]
    times = args.walltime or [min(t, max_time) if max_time else t for t in (2 * 3600, 24 * 3600)]
    account, qos = account_and_qos(args.partition, args.account, args.qos)
    print(f'Account: {account or "Slurm default"}   QoS: {qos or "Slurm default"}')
    print('\nIndependent start estimates for one CPU per worker')
    print(f'{"Workers":>7}  {"Walltime":>10}  {"CPU-hours":>10}  {"Est. wait":>12}  Estimated start (local)')

    reasons = {}
    starting_soon = []
    for n in sorted(set(workers)):
        for seconds in sorted(set(times)):
            budget = n * seconds / 3600
            start_text = ''
            if n > total:
                wait = 'over CPU cap'
            elif max_time and seconds > max_time:
                wait = 'over time cap'
            else:
                try:
                    start = estimated_start(args.partition, n, seconds, account, qos)
                except RuntimeError as error:
                    if not account and 'account must be specified' in str(error).lower():
                        print(f'\nSlurm requires an explicit project account for {args.partition}.')
                        print(f'Retry with: clusterinfo.py {args.partition} --account ACCOUNT --qos QOS')
                        return
                    index = reasons.setdefault(str(error), len(reasons) + 1)
                    wait = f'unknown [{index}]'
                else:
                    delay = max(0, (start - datetime.now().astimezone()).total_seconds())
                    wait = wait_time(delay)
                    start_text = start.strftime('%b %d %H:%M %Z')
                    if delay <= args.within * 60:
                        starting_soon.append((budget, -delay, n, seconds))
            print(f'{n:7}  {walltime(seconds):>10}  {budget:10,.2f}  {wait:>12}  {start_text}',
                  flush=True)

    if starting_soon:
        budget, _, n, seconds = max(starting_soon)
        print(f'\nLargest CPU-hour budget estimated to start within {args.within} minutes: '
              f'{n} workers for {walltime(seconds)} ({budget:,.2f} CPU-hours).')
    else:
        print(f'\nNo tested request has a known start within {args.within} minutes.')
    for reason, index in reasons.items():
        print(f'[{index}] {reason}')
    if any('account' in reason.lower() or 'qos' in reason.lower() for reason in reasons):
        print('For account or QoS errors, set --account and --qos as in gensubmit.py.')
    print('Idle CPUs can be reserved or restricted. Predictions change as jobs enter and leave the queue.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    partition = parser.add_mutually_exclusive_group(required=True)
    partition.add_argument('partition', nargs='?', help='one Slurm partition, e.g. campus')
    partition.add_argument('--partition', dest='named_partition', metavar='PARTITION',
                           help='select the partition using the same option as gensubmit.py')
    parser.add_argument('--workers', type=int, nargs='+', metavar='N',
                        help='worker counts to compare (default: 1, 16, 64, capped at partition size)')
    parser.add_argument('--walltime', type=duration, nargs='+', metavar='TIME',
                        help='walltimes to compare, e.g. 02:00:00 24:00:00 (the defaults, capped at the partition limit)')
    parser.add_argument('--within', type=int, default=60, metavar='MINUTES',
                        help='highlight the largest CPU-hour budget starting within this wait (default: 60 minutes)')
    parser.add_argument('--account', help='project account used for the estimates')
    parser.add_argument('--qos', help='quality of service used for the estimates')
    args = parser.parse_args()
    args.partition = args.partition or args.named_partition
    if ',' in args.partition:
        parser.error('specify one partition per report')
    if args.workers and min(args.workers) < 1:
        parser.error('worker counts must be positive')
    if args.within < 0:
        parser.error('--within must be zero or more minutes')
    try:
        report(args)
    except (RuntimeError, argparse.ArgumentTypeError) as error:
        sys.exit(str(error))


if __name__ == '__main__':
    main()
