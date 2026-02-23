import re
spec = open(r'C:\Users\cires\OneDrive\Documents\projects\faster-blaster\FASTER-BLASTER-OPERATIONS-SUPERSET.md', encoding='utf-8').read()

sections = [
    ('## BLAS LEVEL 1', '## BLAS LEVEL 2', 'blas_l1'),
    ('## BLAS LEVEL 2', '## BLAS LEVEL 3', 'blas_l2'),
    ('## BLAS LEVEL 3', '## BLAS SUMMARY', 'blas_l3'),
    ('### LAPACK DRIVER ROUTINES', '### LAPACK COMPUTATIONAL', 'lapack_drivers'),
    ('### LAPACK COMPUTATIONAL', '### LAPACK AUXILIARY', 'lapack_comp'),
    ('### LAPACK AUXILIARY', '### LAPACK SUMMARY', 'lapack_aux'),
]

print(f"{'Section':<22} {'UniqueNames':>12} {'Numbered':>9} {'SubSum':>7} {'HeaderClaim':>12}")
print('-' * 70)
total_spec = 0
for (start_m, end_m, label) in sections:
    s = spec.find(start_m)
    e = spec.find(end_m)
    text = spec[s:e] if e != -1 else spec[s:]
    all_names = re.findall(r'`([A-Z][A-Z0-9_]+)`', text)
    unique = set(n.lower() for n in all_names)
    numbered = sum(1 for l in text.splitlines() if re.match(r'^\d+\.\s+`[A-Z]', l))
    section_totals = [int(x) for x in re.findall(r'#{3,5}.+?\((\d+) operations?\)', text)]
    sub_sum = sum(section_totals)
    claimed_m = re.search(r'\((\d+) operations?\)', text[:300])
    claimed = claimed_m.group(1) if claimed_m else '?'
    print(f"{label:<22} {len(unique):>12} {numbered:>9} {sub_sum:>7} {claimed:>12}")
    total_spec += sub_sum

print('-' * 70)
print(f"{'TOTAL':<22} {'':>12} {'':>9} {total_spec:>7}")
print()
print("CONCLUSION: The spec header claims vs actual enumerated ops:")
print("  LAPACK Computational header says 840, but only lists 491 named ops")
print("  LAPACK Drivers header says 246, but subsection totals tell the truth")
