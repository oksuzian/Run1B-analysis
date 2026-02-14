#!/usr/bin/env python3
"""Total gencount via prodtools genFilterEff. Requires prodtools on PYTHONPATH.

Usage:
  python analysis/gencount.py <dataset>
  # e.g. mcs dataset:
  python analysis/gencount.py mcs.mu2e.DIOtail0_60MixLowTriggerable-KL.Run1Bab3_best_v1_2.art
  # ntuple dataset (resolved to parent mcs for gencount):
  python analysis/gencount.py nts.mu2e.DIOtail0_60MixLowTriggerable-KL.Run1B-001.root
"""

from utils.genFilterEff import process_dataset
from utils.samweb_wrapper import get_samweb_wrapper
from utils.famtree import get_parents, get_dataset_name, get_first_file_from_dataset


def get_parent_dataset(dataset_name):
    """Return parent dataset name for a dataset, or None if no parents."""
    first_file = get_first_file_from_dataset(dataset_name)
    if not first_file:
        return None
    parents = get_parents(first_file)
    if not parents:
        return None
    return get_dataset_name(parents[0])

def get_total_gencount(dataset_name):
    """Return total gencount for SAM dataset (uses genFilterEff.process_dataset)."""
    if dataset_name.startswith("nts") and dataset_name.endswith(".root"):
        parent = get_parent_dataset(dataset_name)
        if parent:
            dataset_name = parent
    samweb = get_samweb_wrapper()
    summary = process_dataset(dataset_name, samweb, verbosity=0)
    return summary.genevents


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(
        description="Total gencount via genFilterEff (mcs/art or nts.*.root dataset)"
    )
    p.add_argument(
        "dataset",
        help="SAM dataset name (e.g. mcs.*.art or nts.*.root; nts resolved to parent)",
    )
    args = p.parse_args()
    print(get_total_gencount(args.dataset))
