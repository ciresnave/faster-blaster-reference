#!/usr/bin/env python3
"""
Direct build helper: Configure, patch, and build in one step
"""
import subprocess
import re
import sys
import os

os.chdir("build")

# Step 1: Configure
print("[1/3] Configuring with CMake...")
result = subprocess.run(["cmake", "..", "-G", "Ninja", "-DCMAKE_BUILD_TYPE=Release"], 
                       capture_output=True, text=True)
if result.returncode != 0:
    print("❌ CMake failed:")
    print(result.stderr)
    sys.exit(1)
print("✅ CMake configuration successful")

# Step 2: Patch build.ninja IMMEDIATELY before Ninja touches it
print("[2/3] Patching build.ninja...")
with open("build.ninja", "r") as f:
    content = f.read()

# Count flags before
count_before = len(re.findall(r"-Wl,--out-implib", content))

# Remove the problematic flags from LINK_PATH variables and rules
content = re.sub(r"\s*-Wl,--out-implib,[^\s]+", "", content)
content = re.sub(r"\s*-Wl,--major-image-version[^\s,]*(?:,[^\s]*)?", "", content)
content = re.sub(r"\s*-Wl,--minor-image-version[^\s,]*(?:,[^\s]*)?", "", content)
# Clear all TARGET_IMPLIB values (both empty and non-empty paths)
content = re.sub(r"TARGET_IMPLIB = [^\n]*", "TARGET_IMPLIB =", content)
# Also patch rules.ninja to remove $LINK_PATH which carries implib flags
rules_path = os.path.join("CMakeFiles", "rules.ninja")
if os.path.exists(rules_path):
    with open(rules_path, "r") as f:
        rules = f.read()
    # Only remove $LINK_PATH if it expands to produce --out-implib (safe to remove from exe linker rules)
    rules = re.sub(r"(\$LINK_FLAGS \$in -o \$TARGET_FILE) \$LINK_PATH ", r"\1 ", rules)
    with open(rules_path, "w") as f:
        f.write(rules)

with open("build.ninja", "w") as f:
    f.write(content)

count_after = len(re.findall(r"-Wl,--out-implib", content))
print(f"✅ Patched build.ninja (removed {count_before} instances of -Wl,--out-implib)")

# Step 3: Build
print("[3/3] Building test_blas_level1_extended...")
result = subprocess.run(["ninja", "test_blas_level1_extended"], 
                       capture_output=True, text=True)

if result.returncode == 0:
    print("✅ BUILD SUCCESSFUL!")
    print(result.stdout)
else:
    print("❌ BUILD FAILED:")
    print(result.stderr)
    print(result.stdout)
    sys.exit(1)

