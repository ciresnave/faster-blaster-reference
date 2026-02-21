#!/usr/bin/env python3
"""
Minimal test to verify precision infrastructure files compile correctly
"""

import subprocess
import os
import sys
from pathlib import Path

def compile_file(source_file, include_paths, output_obj):
    """Compile a single source file"""
    # Use clang for better error messages
    cmd = [
        "clang",
        "-c",
        str(source_file),
        "-o", str(output_obj),
        "-DUSE_GMP_MPFR=1",
        "-I" + include_paths[0],
    ]
    
    # Add additional include paths
    for inc in include_paths[1:]:
        cmd.append(f"-I{inc}")
    
    print(f"Compiling: {source_file.name}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    
    if result.returncode != 0:
        print(f"❌ FAILED: {source_file.name}")
        print(result.stderr)
        return False
    else:
        print(f"✅ SUCCESS: {source_file.name}")
        return True

def main():
    base_path = Path("c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference")
    src_path = base_path / "src" / "precision"
    include_path = base_path / "include"
    
    os.chdir(base_path)
    
    # Create temp directory for object files
    temp_dir = Path("temp_build")
    temp_dir.mkdir(exist_ok=True)
    
    # Files to compile
    source_files = [
        src_path / "precision_types.c",
        src_path / "precision_config.c",
        src_path / "precision_dispatch.c",
    ]
    
    # Include paths
    include_paths = [
        str(include_path),
        "/msys64/mingw64/include",  # GMP/MPFR headers
    ]
    
    all_passed = True
    for src_file in source_files:
        if src_file.exists():
            obj_file = temp_dir / (src_file.stem + ".o")
            if not compile_file(src_file, include_paths, obj_file):
                all_passed = False
        else:
            print(f"❌ NOT FOUND: {src_file}")
            all_passed = False
    
    print("\n" + "="*60)
    if all_passed:
        print("✅ ALL PRECISION FILES COMPILE SUCCESSFULLY")
        return 0
    else:
        print("❌ SOME FILES FAILED TO COMPILE")
        return 1

if __name__ == "__main__":
    sys.exit(main())

