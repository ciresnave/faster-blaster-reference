#!/usr/bin/env python3
"""
Build script for extended BLAS Level 1 tests
Handles clean build with proper ninja patching
"""
import subprocess
import os
import sys
import shutil

# Set working directory
project_dir = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
build_dir = os.path.join(project_dir, "build_extended")

os.chdir(project_dir)

print("=" * 70)
print("BLAS LEVEL 1 EXTENDED TEST BUILD")
print("=" * 70)

# Step 1: Create/clean build directory
print("\n[1/4] Preparing build directory...")
if os.path.exists(build_dir):
    try:
        shutil.rmtree(build_dir)
        print(f"  ✓ Cleaned existing {build_dir}")
    except Exception as e:
        print(f"  ⚠ Could not clean: {e}")
        sys.exit(1)

try:
    os.makedirs(build_dir)
    print(f"  ✓ Created {build_dir}")
except Exception as e:
    print(f"  ✗ Failed to create directory: {e}")
    sys.exit(1)

# Step 2: CMake configuration
print("\n[2/4] Running CMake configuration...")
os.chdir(build_dir)

cmake_cmd = ["cmake", "..", "-G", "Ninja", "-DCMAKE_BUILD_TYPE=Release"]
result = subprocess.run(cmake_cmd, capture_output=True, text=True)

if result.returncode != 0:
    print("  ✗ CMake failed!")
    print(result.stderr)
    sys.exit(1)
else:
    print("  ✓ CMake configuration successful")

# Step 3: Patch build.ninja
print("\n[3/4] Patching build.ninja...")
try:
    with open("build.ninja", "r") as f:
        content = f.read()
    
    # Count occurrences
    count = len([line for line in content.split('\n') if '--out-implib' in line])
    print(f"  Found {count} lines with --out-implib")
    
    # Apply patches
    import re
    content = re.sub(r'-Wl,--out-implib,[^\s]+', '', content)
    content = re.sub(r'-Wl,--major-image-version[^\s]*', '', content)
    content = re.sub(r'-Wl,--minor-image-version[^\s]*', '', content)
    
    with open("build.ninja", "w") as f:
        f.write(content)
    
    print("  ✓ Patched build.ninja successfully")
except Exception as e:
    print(f"  ⚠ Patching warning: {e}")

# Step 4: Build
print("\n[4/4] Building test_blas_level1_extended...")
build_cmd = ["ninja", "test_blas_level1_extended"]
result = subprocess.run(build_cmd, capture_output=True, text=True)

if result.returncode != 0:
    print("  ✗ Build failed!")
    print("\nBuild output:")
    print(result.stderr[-2000:] if len(result.stderr) > 2000 else result.stderr)
    sys.exit(1)
else:
    exe_path = os.path.join(build_dir, "test_blas_level1_extended.exe")
    if os.path.exists(exe_path):
        print(f"  ✓ Build successful!")
        print(f"  ✓ Executable created: {exe_path}")
        print(f"\n{'='*70}")
        print("SUCCESS! Extended test executable ready.")
        print(f"{'='*70}\n")
        sys.exit(0)
    else:
        print("  ✗ Executable not created!")
        sys.exit(1)

