"""
Regenerate 185 corrupted LAPACK auxiliary files from generation scripts.

This script:
1. Identifies corrupted files (< 100 bytes)
2. Searches all generation scripts for their implementations
3. Extracts code and regenerates files with proper structure
4. Applies LAPACK_AUX decorator
5. Formats with clang-format (if available)
"""

import os
import re
import subprocess
from pathlib import Path
from typing import Dict, Set

# Configuration
SRC_DIR = Path("src/lapack/auxiliary")
SCRIPTS_DIR = Path(".")
BACKUP_DIR = Path("backups") / f"pre_recovery_{Path.cwd().name}"

# Generation scripts that contain auxiliary operations
GENERATION_SCRIPTS = [
    "generate_critical_ops.py",
    "generate_lapack_aux.py",
    "generate_bulk_aux.py",
    "generate_remaining_aux.py",
    "generate_final_aux.py",
    "generate_additional_aux.py",
    "generate_mega_stubs.py",
    "generate_mega_stubs_v2.py",
    "generate_ultra_stubs.py",
    "generate_comprehensive_stubs.py",
]

# LAPACK_AUX decorator template
DECORATOR_TEMPLATE = "LAPACK_AUX "

# File header template
HEADER_TEMPLATE = """/**
 * @file {filename}
 * @brief {operation_name} - {description}
 */

#include <blas_reference.h>
"""


def find_corrupted_files() -> Set[str]:
    """Find all files less than 100 bytes."""
    corrupted = set()
    for file in SRC_DIR.glob("*.c"):
        if file.stat().st_size < 100:
            corrupted.add(file.stem)  # Get name without extension
    print(f"Found {len(corrupted)} corrupted files")
    return corrupted


def extract_code_from_script(script_path: Path) -> Dict[str, str]:
    """Extract operation code from a generation script."""
    if not script_path.exists():
        return {}
    
    try:
        content = script_path.read_text(encoding='utf-8', errors='ignore')
    except Exception as e:
        print(f"Warning: Could not read {script_path}: {e}")
        return {}
    
    operations = {}
    
    # Pattern 1: Dictionary-style definitions
    # Format: 'operation': '''code'''
    pattern1 = r"['\"]([a-z]\w+)['\"]:\s*['\"]{{3}}(.*?)['\"]{{3}}"
    for match in re.finditer(pattern1, content, re.DOTALL):
        op_name = match.group(1)
        op_code = match.group(2).strip()
        operations[op_name] = op_code
    
    # Pattern 2: Function definitions in code strings
    # Format: void operation_(...) { ... }
    pattern2 = r"(void\s+([a-z]\w+)_\([^)]+\)\s*{[^}]*})"
    for match in re.finditer(pattern2, content, re.DOTALL):
        full_code = match.group(1)
        op_name = match.group(2)
        operations[op_name] = full_code
    
    # Pattern 3: Multi-line string assignments
    # Format: operation_code = """..."""
    pattern3 = r"([a-z]\w+)_code\s*=\s*['\"]{{3}}(.*?)['\"]{{3}}"
    for match in re.finditer(pattern3, content, re.DOTALL):
        op_name = match.group(1)
        op_code = match.group(2).strip()
        operations[op_name] = op_code
    
    return operations


def search_all_scripts() -> Dict[str, str]:
    """Search all generation scripts for operation implementations."""
    all_operations = {}
    
    for script_name in GENERATION_SCRIPTS:
        script_path = SCRIPTS_DIR / script_name
        ops = extract_code_from_script(script_path)
        if ops:
            print(f"Found {len(ops)} operations in {script_name}")
            all_operations.update(ops)
    
    return all_operations


def apply_decorator(code: str) -> str:
    """Apply LAPACK_AUX decorator to function definition."""
    # Find the function definition
    func_pattern = r"(void\s+[a-z]\w+_\s*\([^)]+\))"
    
    def replacer(match):
        func_def = match.group(1)
        if "LAPACK_AUX" not in func_def:
            return f"{DECORATOR_TEMPLATE}{func_def}"
        return func_def
    
    return re.sub(func_pattern, replacer, code)


def add_includes(code: str, filename: str) -> str:
    """Ensure proper includes are present."""
    op_name = filename.replace('.c', '').upper()
    
    # Check if includes are already present
    if "#include" not in code:
        header = HEADER_TEMPLATE.format(
            filename=filename,
            operation_name=op_name,
            description="LAPACK auxiliary operation"
        )
        return header + "\n" + code
    return code


def regenerate_file(filename: str, code: str) -> bool:
    """Regenerate a single file with proper structure."""
    filepath = SRC_DIR / filename
    
    try:
        # Add header and includes if missing
        full_code = add_includes(code, filename)
        
        # Apply decorator
        full_code = apply_decorator(full_code)
        
        # Write file
        filepath.write_text(full_code, encoding='utf-8')
        
        # Format with clang-format if available
        try:
            subprocess.run(
                ["clang-format", "-i", str(filepath)],
                check=False,
                capture_output=True,
                timeout=5
            )
        except Exception:
            pass  # clang-format not available or failed, continue anyway
        
        return True
    
    except Exception as e:
        print(f"Error regenerating {filename}: {e}")
        return False


def create_backup():
    """Create backup of current state."""
    if BACKUP_DIR.exists():
        print(f"Backup already exists: {BACKUP_DIR}")
        return
    
    print(f"Creating backup: {BACKUP_DIR}")
    BACKUP_DIR.mkdir(parents=True, exist_ok=True)
    
    # Copy all auxiliary files
    for file in SRC_DIR.glob("*.c"):
        dest = BACKUP_DIR / file.name
        dest.write_bytes(file.read_bytes())
    
    print(f"Backed up {len(list(BACKUP_DIR.glob('*.c')))} files")


def main():
    print("=" * 80)
    print("LAPACK Auxiliary Files Recovery")
    print("=" * 80)
    print()
    
    # Step 1: Create backup
    create_backup()
    print()
    
    # Step 2: Find corrupted files
    corrupted = find_corrupted_files()
    if not corrupted:
        print("No corrupted files found!")
        return
    print()
    
    # Step 3: Search all scripts for implementations
    print("Searching generation scripts...")
    all_operations = search_all_scripts()
    print(f"Total operations found in scripts: {len(all_operations)}")
    print()
    
    # Step 4: Match corrupted files with implementations
    found = set(corrupted) & set(all_operations.keys())
    missing = corrupted - found
    
    print(f"Can regenerate: {len(found)} files")
    print(f"Still missing: {len(missing)} files")
    print()
    
    if missing:
        print("Missing implementations for:")
        for op in sorted(missing)[:10]:
            print(f"  - {op}")
        if len(missing) > 10:
            print(f"  ... and {len(missing) - 10} more")
        print()
    
    # Step 5: Regenerate found files
    print("Regenerating files...")
    success = 0
    failed = 0
    
    for op_name in sorted(found):
        filename = f"{op_name}.c"
        code = all_operations[op_name]
        
        if regenerate_file(filename, code):
            success += 1
            if success % 10 == 0:
                print(f"  Regenerated {success}/{len(found)} files...")
        else:
            failed += 1
            print(f"  Failed: {filename}")
    
    print()
    print("=" * 80)
    print("Recovery Summary")
    print("=" * 80)
    print(f"Corrupted files found: {len(corrupted)}")
    print(f"Successfully regenerated: {success}")
    print(f"Failed to regenerate: {failed}")
    print(f"Still missing: {len(missing)}")
    print()
    
    if success > 0:
        print(f"✅ Regenerated {success} files successfully!")
    
    if missing:
        print(f"⚠️  {len(missing)} files still need manual reconstruction")
        # Save missing list for manual review
        missing_file = Path("missing_operations.txt")
        missing_file.write_text("\n".join(sorted(missing)))
        print(f"   List saved to: {missing_file}")
    
    print()
    print("Next steps:")
    print("1. Verify compilation: cd build && cmake --build .")
    print("2. Check missing operations: cat missing_operations.txt")
    print("3. Run tests: ctest")


if __name__ == "__main__":
    main()

