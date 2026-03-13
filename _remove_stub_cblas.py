"""
Remove stub cblas_ wrappers (int *info only) from lapack_computational_cblas_wrappers.c
and matching broken declarations from lapack_cblas_wrappers.h
"""
import os
import re

WRAPPERS_FILE = 'src/lapack/computational/lapack_computational_cblas_wrappers.c'
HEADER_FILE = 'include/lapack_cblas_wrappers.h'

with open(WRAPPERS_FILE, 'r', encoding='utf-8', errors='ignore') as f:
    content = f.read()

# Pattern: comment block + extern + stub FBR_EXPORT void cblas_xxx(int *info) { ... }
# Remove chunks that look like:
#   /* funcname */
#   extern void funcname(int *info);
#   FBR_EXPORT void cblas_funcname(int *info) {
#       funcname(info);
#   }
# 
# We also need to handle version like:
#   FBR_EXPORT void cblas_funcname(int *info) {
#       funcname(info);
#   }

# Count before
before_count = content.count('FBR_EXPORT void cblas_')
before_int_count = content.count('FBR_EXPORT void cblas_\w+\(int')

# First, remove blocks that have the stub pattern:
# /* comment */ \n extern void name(int *info);\n FBR_EXPORT void cblas_name(int *info) { ... }
pattern = r'/\*\s*\w+\s*\*/\s*\nextern void \w+\(int \*info\);\s*\nFBR_EXPORT void cblas_\w+\(int \*info\)\s*\{[^}]*\}\n?'
new_content, n1 = re.subn(pattern, '', content)
print(f"Removed {n1} stub blocks (with comment+extern)")

# Also handle version without leading comment
pattern2 = r'extern void \w+\(int \*info\);\s*\nFBR_EXPORT void cblas_\w+\(int \*info\)\s*\{[^}]*\}\n?'
new_content, n2 = re.subn(pattern2, '', new_content)
print(f"Removed {n2} stub blocks (extern only)")

# Also handle standalone stub cblas wrappers
pattern3 = r'FBR_EXPORT void cblas_\w+\(int \*info\)\s*\{[^}]*\}\n?'
new_content, n3 = re.subn(pattern3, '', new_content)
print(f"Removed {n3} standalone stub wrappers")

after_count = new_content.count('FBR_EXPORT void cblas_')
after_int_count = len(re.findall(r'FBR_EXPORT void cblas_\w+\(int\s*\*info\)', new_content))
print(f"Remaining cblas void stubs: {after_int_count}")
print(f"Total cblas entries before: {before_count}, after: {after_count}")

with open(WRAPPERS_FILE, 'w', encoding='utf-8') as f:
    f.write(new_content)

print(f"\nUpdated: {WRAPPERS_FILE}")

# Now fix lapack_cblas_wrappers.h - remove broken stub declarations
if os.path.exists(HEADER_FILE):
    with open(HEADER_FILE, 'r', encoding='utf-8', errors='ignore') as f:
        header = f.read()
    
    # Remove: void cblas_fname(int *info);  or just comments about stubs
    pattern_h = r'void cblas_\w+\(int \*info\)\s*;\n?'
    header_new, hn = re.subn(pattern_h, '', header)
    print(f"\nRemoved {hn} stub declarations from header")
    
    with open(HEADER_FILE, 'w', encoding='utf-8') as f:
        f.write(header_new)
    print(f"Updated: {HEADER_FILE}")
