#!/usr/bin/env python3
"""Query SimEfficiencies2 from the conditions DB and cache to JSON.

Requires: muse setup ops (for DbService)
Usage:    python analysis/cache_simeff.py [--run 1440 --purpose Sim_best --version v1_4]

Output:   analysis/simeff_cache.json
"""

import argparse
import json
import os

import DbService

_script_dir = os.path.dirname(os.path.abspath(__file__))
CACHE_FILE = os.path.join(_script_dir, "simeff_cache.json")


def query_simeff(run, purpose, version):
    """Query SimEfficiencies2 and return (MuBeamCat_rate, MuminusStopsCat_rate)."""
    dbtool = DbService.DbTool()
    dbtool.init()
    dbtool.setArgs([
        "print-run", "--purpose", purpose, "--version", version,
        "--run", str(run), "--table", "SimEfficiencies2", "--content",
    ])
    dbtool.run()
    result = dbtool.getResult()

    rate = 1.0
    mu_beam = mu_stops = None
    for line in result.split("\n"):
        words = line.split(",")
        if words[0] == "MuBeamCat":
            mu_beam = float(words[3])
            rate *= mu_beam
        elif words[0] == "MuminusStopsCat":
            mu_stops = float(words[3])
            rate *= mu_stops

    if mu_beam is None or mu_stops is None:
        raise RuntimeError(f"SimEfficiencies2 not found for run={run}, "
                           f"purpose={purpose}, version={version}")
    return mu_beam, mu_stops


def main():
    parser = argparse.ArgumentParser(description="Cache SimEfficiencies2 from DB")
    parser.add_argument("--run", type=int, default=1440)
    parser.add_argument("--purpose", default="Sim_best")
    parser.add_argument("--version", default="v1_4")
    args = parser.parse_args()

    # Load existing cache
    cache = {}
    if os.path.exists(CACHE_FILE):
        with open(CACHE_FILE) as f:
            cache = json.load(f)

    mu_beam, mu_stops = query_simeff(args.run, args.purpose, args.version)
    key = str(args.run)
    cache[key] = {
        "MuBeamCat_rate": mu_beam,
        "MuminusStopsCat_rate": mu_stops,
        "purpose": args.purpose,
        "version": args.version,
    }
    print(f"Run {args.run}: MuBeamCat={mu_beam}, MuminusStopsCat={mu_stops}")
    print(f"  stopped_mu_per_POT = {mu_beam * mu_stops * 1000:.6e}")

    with open(CACHE_FILE, "w") as f:
        json.dump(cache, f, indent=2)
    print(f"Saved: {CACHE_FILE}")


if __name__ == "__main__":
    main()
