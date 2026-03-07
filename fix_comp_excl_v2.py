"""
Fix COMP exclusion: remove potrf_ref, pbtrf, pptrf patterns that inadvertently
block needed symbols:
  - [sdcz]potrf_ref\\.c$ → spotrf_ref, dpotrf_ref, cpotrf_ref, zpotrf_ref
    (called by chegv_ref.c, chegvd_ref.c, chegvx_ref.c — compiled drivers)
  - [sdcz]pbtrf\\.c$ → spbtrf_, dpbtrf_, cpbtrf_, zpbtrf_
    (called by posv_pbsv_ppsv_impl.c via extern — compiled driver)
  - [sdcz]pptrf\\.c$ → spptrf_, dpptrf_, cpptrf_, zpptrf_
    (called by posv_pbsv_ppsv_impl.c via extern — compiled driver)
"""

BS = chr(92)
BB = BS + BS  # double backslash, as on-disk in CMake file

cmake_path = 'CMakeLists.txt'
with open(cmake_path, 'r', encoding='utf-8') as f:
    content = f.read()

# Anchor on SHARED DLL section comment, find COMP exclusion right after DRIVER block
shared_marker = 'SHARED DLL DUPLICATE'
shared_pos = content.find(shared_marker)
if shared_pos == -1:
    print('FAIL: SHARED DLL marker not found')
    exit(1)

# Find COMP exclusion block in the SHARED DLL section
comp_marker = 'list(FILTER LAPACK_COMP_SOURCES EXCLUDE REGEX'
comp_pos = content.find(comp_marker, shared_pos)
aux_marker = 'list(FILTER LAPACK_AUX_SOURCES EXCLUDE REGEX'
aux_pos = content.find(aux_marker, comp_pos)

if comp_pos == -1 or aux_pos == -1:
    print('FAIL: Could not find COMP or AUX block after SHARED DLL marker')
    exit(1)

block = content[comp_pos:aux_pos]
print('COMP block found, length:', len(block))
print('Current COMP block:')
print(block)

# The patterns to remove (with their surrounding pipe and escaping as in file):
# The file has (conceptually): ...pbtrf_ref\\.c$|[sdcz]pbtrf\\.c$|[sdcz]pptrf\\.c$|...
# After previous fix_comp_revert.py, valid ones were reverted to _ref.c, 
# but pbtrf and pptrf were kept as plain .c

# We need to remove these 3 sub-patterns from the REGEX:
removals = [
    '[sdcz]potrf_ref' + BB + '.c$|',
    '[sdcz]pbtrf' + BB + '.c$|',
    '[sdcz]pptrf' + BB + '.c$|',
]

# Also try without trailing pipe (if at end of expression)
removals_no_pipe_prefix = [
    '|[sdcz]potrf_ref' + BB + '.c$',
    '|[sdcz]pbtrf' + BB + '.c$',
    '|[sdcz]pptrf\\.c$',
]

new_block = block
removed = []

for pat in removals:
    if pat in new_block:
        new_block = new_block.replace(pat, '', 1)
        removed.append(pat)
    else:
        # Try without leading bracket
        print(f'  (pattern not found with trailing pipe: {repr(pat)})')

# Also try to remove if they appear without trailing pipe
for pat in removals_no_pipe_prefix:
    actual = pat.replace('\\.', BB + '.')
    if actual in new_block:
        new_block = new_block.replace(actual, '', 1)
        removed.append(actual)
    elif pat in new_block:
        new_block = new_block.replace(pat, '', 1)
        removed.append(pat)

print(f'\nRemoved {len(removed)} patterns: {removed}')
print('\nNew COMP block:')
print(new_block)

if new_block != block:
    content = content[:comp_pos] + new_block + content[aux_pos:]
    with open(cmake_path, 'w', encoding='utf-8') as f:
        f.write(content)
    print('\nSUCCESS: CMakeLists.txt updated')
else:
    print('\nWARNING: No changes made - patterns may already be removed or have different form')
    # Print the raw block to diagnose
    print('Raw block repr (first 800 chars):')
    print(repr(block[:800]))
