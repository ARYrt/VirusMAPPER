#!/usr/bin/env python3
"""What a month can cost, worked out before anything is deployed.

deploy.sh refuses settings whose worst case passes the ceiling, and
tests/test_online_beta_infra.py checks the defaults in infra/beta.yaml. The
prices, and where each one was read, are in infra/PRICES.md. US dollars,
us-east-1, 30 December 2026, before tax.
"""

import argparse
import sys

VCPU_HOUR = 0.04048        # Fargate, Linux on x86
GB_HOUR = 0.004445
IPV4_HOUR = 0.005          # each job holds a public address while it runs

#: The most a month may cost, whatever happens. Set by the owner.
CEILING = 20.0

#: Billed minutes beyond a run's time limit: AWS bills from the start of the
#: image download, and the limit counts from the start of the container.
OVERHEAD_MINUTES = 5

#: Everything that is not compute, rounded up: two stored images, a month of
#: uploads and results that live two days, logs, requests.
FIXED = 1.0

#: What Fargate offers, in GB per vCPU count.
MEMORY_GB = {1: range(2, 9), 2: range(4, 17), 4: range(8, 31)}


def per_hour(vcpu, memory_mb):
    return vcpu * VCPU_HOUR + memory_mb / 1024 * GB_HOUR + IPV4_HOUR


def month(vcpu, memory_mb, minutes, runs, fixed=FIXED):
    """`runs` runs that each use all of `minutes`."""

    hours = runs * (minutes + OVERHEAD_MINUTES) / 60
    return hours * per_hour(vcpu, memory_mb) + fixed


def one_day(vcpu, memory_mb):
    """One job after another for a day: what late billing data can hide."""

    return 24 * per_hour(vcpu, memory_mb)


def problems(vcpu, memory_mb, minutes, runs, stop_at, ceiling=CEILING):
    found = []
    if vcpu not in MEMORY_GB or memory_mb % 1024 or memory_mb // 1024 not in MEMORY_GB[vcpu]:
        found.append("Fargate does not offer %s vCPU with %s MB" % (vcpu, memory_mb))
        return found
    worst = month(vcpu, memory_mb, minutes, runs)
    if worst >= ceiling:
        found.append("%d runs of %d minutes could cost $%.2f a month, over the $%.0f ceiling"
                     % (runs, minutes, worst, ceiling))
    late = stop_at + one_day(vcpu, memory_mb)
    if late > ceiling:
        found.append("a budget stop at $%.2f that arrives a day late could reach $%.2f, "
                     "over the $%.0f ceiling" % (stop_at, late, ceiling))
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--vcpu", type=int, default=4)
    parser.add_argument("--memory-mb", type=int, default=8192)
    parser.add_argument("--minutes", type=int, default=60)
    parser.add_argument("--runs", type=int, default=60)
    parser.add_argument("--stop-at", type=float, default=15)
    args = parser.parse_args()
    found = problems(args.vcpu, args.memory_mb, args.minutes, args.runs, args.stop_at)
    for problem in found:
        sys.stderr.write("REFUSED: %s\n" % problem)
    if found:
        return 1
    print("One hour of one job:              $%.4f" % per_hour(args.vcpu, args.memory_mb))
    print("Worst month, %3d runs of %3d min:  $%.2f"
          % (args.runs, args.minutes,
             month(args.vcpu, args.memory_mb, args.minutes, args.runs)))
    print("Budget stop, arriving a day late: $%.2f"
          % (args.stop_at + one_day(args.vcpu, args.memory_mb)))
    print("Ceiling:                          $%.2f" % CEILING)
    return 0


if __name__ == "__main__":
    sys.exit(main())
