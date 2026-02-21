"""
Apply LAPACK_AUX decorator to all auxiliary files that need it.
"""

import re
import subprocess
from pathlib import Path

SRC_DIR = Path("src/lapack/auxiliary")

def has_decorator(content: str) -> bool:
    """Check if file already has LAPACK_AUX decorator."""
    return "LAPACK_AUX" in content

def apply_decorator(content: str) -> str:
    """Apply LAPACK_AUX decorator to function definitions."""
    # Pattern to match function definitions
    # Matches: void function_name_(params)
    pattern = r'(\n)(void\s+[a-z]\w+_\s*\([^)]+\))'
    
    def replacer(match):
        newline = match.group(1)
        func_def = match.group(2)
        
        # Check if decorator already present in the line before
        if "LAPACK_AUX" in content[max(0, match.start()-50):match.start()]:
            return match.group(0)
        
        return f"{newline}LAPACK_AUX {func_def}"
    
    result = re.sub(pattern, replacer, content)
    
    # Special case: if function is at start of file (after includes)
    if result.startswith("void ") and "LAPACK_AUX" not in result[:100]:
        result = re.sub(r'^(void\s+[a-z]\w+_\s*\([^)]+\))', r'LAPACK_AUX \1', result)
    
    return result

def process_file(filepath: Path) -> bool:
    """Process a single file."""
    try:
        content = filepath.read_text(encoding='utf-8', errors='ignore')
        
        # Skip if already decorated
        if has_decorator(content):
            return False
        
        # Skip if empty or corrupted
        if len(content) < 50:
            return False
        
        # Apply decorator
        new_content = apply_decorator(content)
        
        # Only write if changed
        if new_content != content:
            filepath.write_text(new_content, encoding='utf-8')
            
            # Format with clang-format if available
            try:
                subprocess.run(
                    ["clang-format", "-i", str(filepath)],
                    check=False,
                    capture_output=True,
                    timeout=5
                )
            except Exception:
                pass
            
            return True
        
        return False
    
    except Exception as e:
        print(f"Error processing {filepath.name}: {e}")
        return False

def main():
    print("=" * 80)
    print("Applying LAPACK_AUX Decorators")
    print("=" * 80)
    print()
    
    files = sorted(SRC_DIR.glob("*.c"))
    print(f"Total auxiliary files: {len(files)}")
    print()
    
    processed = 0
    skipped = 0
    errors = 0
    
    for filepath in files:
        if filepath.stat().st_size < 100:
            # Skip corrupted files
            errors += 1
            continue
        
        if process_file(filepath):
            processed += 1
            if processed % 50 == 0:
                print(f"  Processed {processed} files...")
        else:
            skipped += 1
    
    print()
    print("=" * 80)
    print("Decorator Application Summary")
    print("=" * 80)
    print(f"Total files: {len(files)}")
    print(f"Decorated: {processed}")
    print(f"Already had decorator: {skipped}")
    print(f"Corrupted/skipped: {errors}")
    print()
    
    if processed > 0:
        print(f"✅ Applied LAPACK_AUX decorator to {processed} files!")
    
    if errors > 0:
        print(f"⚠️  {errors} files still corrupted and need regeneration")


if __name__ == "__main__":
    main()

