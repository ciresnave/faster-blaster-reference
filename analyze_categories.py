#!/usr/bin/env python3
"""Analyze what we have vs what's expected in each category"""

import csv
from collections import defaultdict

# Read current inventory
with open('operation_inventory.csv', 'r') as f:
    reader = csv.DictReader(f)
    data = list(reader)

# Group by category
by_category = defaultdict(list)
for row in data:
    cat = row['Category']
    op = row['Filename'].replace('.c', '').lower()
    by_category[cat].append(op)

print("=" * 80)
print("CURRENT INVENTORY ANALYSIS")
print("=" * 80)

for cat in sorted(by_category.keys()):
    ops = by_category[cat]
    print(f"\n{cat}: {len(ops)} operations")
    
    # Check for patterns that might explain extras
    if cat == 'LAPACK Comp':
        # Count by prefix
        prefixes = defaultdict(int)
        for op in ops:
            if len(op) > 0:
                prefix = op[0]
                prefixes[prefix] += 1
        print(f"  By prefix: s={prefixes.get('s',0)}, d={prefixes.get('d',0)}, " +
              f"c={prefixes.get('c',0)}, z={prefixes.get('z',0)}, " +
              f"other={sum(v for k,v in prefixes.items() if k not in 'sdcz')}")
        
        # Look for unblocked variants (functions ending in '2')
        unblocked = [op for op in ops if op.endswith('2')]
        print(f"  Unblocked variants (*2): {len(unblocked)}")
        
        # Look for auxiliary computational (like larf, larfg, etc)
        aux_comp = [op for op in ops if op.startswith(('slar', 'dlar', 'clar', 'zlar', 
                                                         'slat', 'dlat', 'clat', 'zlat',
                                                         'slag', 'dlag', 'clag', 'zlag'))]
        print(f"  Auxiliary computational (lar*/lat*/lag*): {len(aux_comp)}")
        
    elif cat == 'LAPACK Aux':
        # Count by prefix
        prefixes = defaultdict(int)
        for op in ops:
            if len(op) > 0:
                prefix = op[0]
                prefixes[prefix] += 1
        print(f"  By prefix: s={prefixes.get('s',0)}, d={prefixes.get('d',0)}, " +
              f"c={prefixes.get('c',0)}, z={prefixes.get('z',0)}, " +
              f"other={sum(v for k,v in prefixes.items() if k not in 'sdcz')}")

print("\n" + "=" * 80)
print("EXPECTED vs ACTUAL")
print("=" * 80)

expected = {
    'BLAS L1': 56,
    'BLAS L2': 74,
    'BLAS L3': 30,
    'LAPACK Driver': 232,
    'LAPACK Comp': 491,
    'LAPACK Aux': 380,
}

print(f"\n{'Category':<20} {'Expected':>10} {'Actual':>10} {'Difference':>12}")
print("-" * 54)
for cat in ['BLAS L1', 'BLAS L2', 'BLAS L3', 'LAPACK Driver', 'LAPACK Comp', 'LAPACK Aux']:
    exp = expected.get(cat, 0)
    act = len(by_category.get(cat, []))
    diff = act - exp
    sign = '+' if diff > 0 else ''
    print(f"{cat:<20} {exp:>10} {act:>10} {sign}{diff:>11}")

print(f"\n{'TOTAL':<20} {sum(expected.values()):>10} {sum(len(by_category.get(cat, [])) for cat in expected.keys()):>10}")

# Check if unblocked and auxiliary computational explain the difference
comp_ops = by_category.get('LAPACK Comp', [])
unblocked = [op for op in comp_ops if op.endswith('2')]
aux_comp = [op for op in comp_ops if op.startswith(('slar', 'dlar', 'clar', 'zlar', 
                                                     'slat', 'dlat', 'clat', 'zlat',
                                                     'slag', 'dlag', 'clag', 'zlag'))]

print("\n" + "=" * 80)
print("HYPOTHESIS: Extra Comp = Unblocked + Auxiliary Computational")
print("=" * 80)
print(f"Extra Comp operations: +{len(comp_ops) - 491}")
print(f"Unblocked variants (*2): {len(unblocked)}")
print(f"Auxiliary computational: {len(aux_comp)}")
print(f"Overlap: {len(set(unblocked) & set(aux_comp))}")
print(f"Total unique extra: {len(set(unblocked) | set(aux_comp))}")

