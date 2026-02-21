#!/usr/bin/env python3
"""Update CMakeLists.txt to include all generated files"""

import os
from pathlib import Path

cmake_path = Path(r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\CMakeLists.txt")
src_base = Path(r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src")

def collect_files(section_path, prefix):
    """Collect C files from a section"""
    files = []
    if section_path.exists():
        for cf in sorted(section_path.glob("*.c")):
            if "placeholder" not in cf.name:
                rel_path = cf.relative_to(src_base.parent)
                files.append(f"    {rel_path.as_posix()}")
    return files

# Collect all generated files
level2_files = collect_files(src_base / "blas" / "level2", "BLAS Level 2")
level3_files = collect_files(src_base / "blas" / "level3", "BLAS Level 3")
computational_files = collect_files(src_base / "lapack" / "computational", "LAPACK Computational")
driver_files = collect_files(src_base / "lapack" / "drivers", "LAPACK Drivers")
auxiliary_files = collect_files(src_base / "lapack" / "auxiliary", "LAPACK Auxiliary")

# Read CMakeLists.txt
with open(cmake_path) as f:
    content = f.read()

# Replace Level 2 section
level2_start = content.find("# BLAS Level 2 (")
level2_end = content.find(")set(LAPACK_SOURCES", level2_start)

new_level2 = "# BLAS Level 2 (" + str(len(level2_files)) + " operations)\n"
new_level2 += "\n".join(level2_files) + "\n"

content = content[:level2_start] + new_level2 + content[level2_end:]

# Replace Level 3 section
level3_start = content.find("# BLAS Level 3 (")
level3_end = content.find(")set(LAPACK_SOURCES", level3_start)

new_level3 = "# BLAS Level 3 (" + str(len(level3_files)) + " operations)\n"
new_level3 += "\n".join(level3_files) + "\n"

content = content[:level3_start] + new_level3 + content[level3_end:]

# Update drivers
drivers_start = content.find("# LAPACK Drivers (")
drivers_end = content.find("src/lapack/drivers/placeholder", drivers_start)
drivers_end = content.find("\n", drivers_end) + 1

new_drivers = "# LAPACK Drivers (" + str(len(driver_files)) + " operations)\n"
new_drivers += "\n".join(driver_files) + "\n"

content = content[:drivers_start] + new_drivers + content[drivers_end:]

# Update computational
comp_start = content.find("# LAPACK Computational (")
comp_end = content.find("# LAPACK Auxiliary", comp_start)

new_comp = "# LAPACK Computational (" + str(len(computational_files)) + " operations)\n"
new_comp += "\n".join(computational_files) + "\n\n"

content = content[:comp_start] + new_comp + content[comp_end:]

# Update auxiliary
aux_start = content.find("# LAPACK Auxiliary (")
aux_end = content.find(")", aux_start) + 1
if "placeholder" in content[aux_start:aux_end]:
    aux_end = content.find("src/lapack/auxiliary/placeholder", aux_start)
    aux_end = content.find("\n", aux_end) + 1
    
    new_aux = "# LAPACK Auxiliary (" + str(len(auxiliary_files)) + " operations)\n"
    new_aux += "\n".join(auxiliary_files) + "\n"
    
    content = content[:aux_start] + new_aux + content[aux_end:]

# Write back
with open(cmake_path, 'w') as f:
    f.write(content)

print(f"✓ Updated CMakeLists.txt")
print(f"  - Level 2: {len(level2_files)} files")
print(f"  - Level 3: {len(level3_files)} files")
print(f"  - Drivers: {len(driver_files)} files")
print(f"  - Computational: {len(computational_files)} files")
print(f"  - Auxiliary: {len(auxiliary_files)} files")
print(f"  Total: {len(level2_files) + len(level3_files) + len(driver_files) + len(computational_files) + len(auxiliary_files)} source files")

