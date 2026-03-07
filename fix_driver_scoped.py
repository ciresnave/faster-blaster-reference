"""
Fix the DRIVER exclusion block specifically using scoped replacement.
Only changes patterns within the DRIVER filter block, not globally.
"""
with open('CMakeLists.txt', 'r', encoding='utf-8') as f:
    content = f.read()

# Find the main DRIVER exclusion block (after the preamble ones)
comp_marker = 'list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX'
driver_marker = 'list(FILTER LAPACK_DRIVER_SOURCES EXCLUDE REGEX\n    "[cz]gesv'

dstart = content.find(driver_marker)
if dstart == -1:
    print("Driver marker not found!")
    exit(1)

dend = content.find(comp_marker, dstart)
if dend == -1:
    print("COMP marker not found!")
    exit(1)

driver_block = content[dstart:dend]
print("Driver block found, length:", len(driver_block))

# CMake file content: each \\ is two chars (backslash followed by backslash)
# Pattern in file: getrf\\.c$  (that's: g,e,t,r,f,\,\,.,c,$)
# We want: getrf_ref\\.c$
bad_to_good = [
    ('getrf\\.c$',   'getrf_ref\\.c$'),
    ('getri\\.c$',   'getri_ref\\.c$'),
    ('geqrf\\.c$',   'geqrf_ref\\.c$'),
    ('potrf\\.c$',   'potrf_ref\\.c$'),
    ('potri\\.c$',   'potri_ref\\.c$'),
    ('orgqr\\.c$',   'orgqr_ref\\.c$'),
    ('ormqr\\.c$',   'ormqr_ref\\.c$'),
    ('syev\\.c$',    'syev_ref\\.c$'),
]

fixed_block = driver_block
for bad, good in bad_to_good:
    if bad in fixed_block:
        fixed_block = fixed_block.replace(bad, good)
        print(f"  Fixed: {bad!r} -> {good!r}")
    else:
        print(f"  NOT FOUND: {bad!r}")

if fixed_block != driver_block:
    content = content[:dstart] + fixed_block + content[dend:]
    with open('CMakeLists.txt', 'w', encoding='utf-8') as f:
        f.write(content)
    print("CMakeLists.txt updated with DRIVER fixes.")
else:
    print("No changes made to driver block (already correct or patterns not found).")
