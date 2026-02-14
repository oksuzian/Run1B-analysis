#!/usr/bin/env python3
"""Test gencount-based normalization.

This demonstrates the difference between using reconstructed events (n_nts)
vs total generated events (gencount) for normalization.
"""

import sys
import os
sys.path.insert(0, os.path.dirname(__file__))

from normalization import Norm
from gencount import get_total_gencount

# Example: CE dataset (mcs.*.art or nts.*.root; nts resolved to parent in gencount)
ce_dataset = "mcs.mu2e.CeEndpointMixLowTriggerable-KL.Run1B-001.art"
n_nts_ce = 2889127  # Number of reconstructed events (from your output)

# Setup normalization
norm = Norm(run=1440, mode='Low', weeks=1)
rue = 1e-9

print("="*70)
print("CE Normalization Comparison")
print("="*70)

# Expected yield (same for both methods)
ce_yield = norm.ce_yield(rue=rue)
print(f"\nExpected CE yield (Rmue={rue:.1e}): {ce_yield:.2f} events")

# OLD METHOD: Using reconstructed events (INCORRECT - doesn't account for acceptance)
print(f"\n--- OLD METHOD (using n_nts = {n_nts_ce}) ---")
weight_old = norm.ce_weight(n_nts=n_nts_ce, rue=rue)
print(f"  Weight per event: {weight_old:.6e}")
print(f"  Acceptance implicitly included: NO")

# NEW METHOD: Using gencount via genFilterEff (CORRECT)
print(f"\n--- NEW METHOD (using genFilterEff for gencount) ---")
try:
    gencount = get_total_gencount(ce_dataset)
    weight_new = norm.ce_weight_from_gencount(rue=rue, gencount=gencount, verbosity=0)

    print(f"  Total generated events: {gencount}")
    print(f"  Weight per event: {weight_new:.6e}")
    print(f"  Acceptance implicitly included: YES")

    acceptance = n_nts_ce / gencount
    print(f"\n  Implied acceptance: {acceptance:.4f} ({acceptance*100:.2f}%)")
    print(f"  Weight ratio (old/new): {weight_old/weight_new:.4f}")
    print(f"  Expected ratio (1/acceptance): {1/acceptance:.4f}")
except Exception as e:
    print(f"  Failed (need prodtools + SAM): {e}")

print("\n" + "="*70)
print("CONCLUSION:")
print("  - OLD method inflates weight by 1/acceptance")
print("  - NEW method gives correct weight where acceptance is implicit")
print("  - Sensitivity estimates using OLD method are too optimistic!")
print("="*70)
