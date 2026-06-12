#!/usr/bin/env python3
"""
Patch Ninja rule templates to remove Windows import-library flags from executable
link rules.

Recent CMake + Clang/lld configurations can emit either GNU-style flags like
`-Wl,--out-implib,...` or MSVC-style flags like `-Wl,/IMPLIB:...`, plus image
version arguments. Those flags are valid for DLLs but break console test
executables by making lld-link look for nonexistent import libraries.
"""

import re
import sys
from pathlib import Path


PATCH_PATTERNS = (
    r'-Wl,--out-implib,\$TARGET_IMPLIB\s*',
    r'-Wl,/IMPLIB:\$TARGET_IMPLIB\s*',
    r'-Wl,--major-image-version,\$TARGET_VERSION_MAJOR(?:,--minor-image-version,\$TARGET_VERSION_MINOR)?\s*',
    r'-Wl,--major-image-version,0(?:,--minor-image-version,0)?\s*',
    r'-Wl,/VERSION:\$TARGET_VERSION_MAJOR(?:\.\$TARGET_VERSION_MINOR)?\s*',
    r'-Wl,/VERSION:0(?:\.0)?\s*',
)


def patch_rule_block(block):
    """Remove DLL/import-library flags only from executable linker rules."""
    if not block.startswith('rule C_EXECUTABLE_LINKER__'):
        return block

    patched = block
    for pattern in PATCH_PATTERNS:
        patched = re.sub(pattern, '', patched)

    return re.sub(r'  +', ' ', patched)

def patch_ninja_rules(rules_file):
    """Remove DLL/import-library flag sequences from Ninja linker rules."""
    if not Path(rules_file).exists():
        print(f"ERROR: {rules_file} not found")
        return False
    
    with open(rules_file, 'r', encoding='utf-8') as f:
        content = f.read()
    
    original = content

    rule_pattern = re.compile(r'(^rule [^\n]+\n(?: [^\n]*\n)*)', re.MULTILINE)
    content = rule_pattern.sub(lambda match: patch_rule_block(match.group(1)), content)
    
    if content != original:
        with open(rules_file, 'w', encoding='utf-8') as f:
            f.write(content)
        print(f"✓ Patched {rules_file} - DLL flags removed from rule template")
        return True
    else:
        # No changes necessary - treat as success so this patch step is best-effort
        print(f"ℹ️  No changes made to {rules_file} (already patched)")
        return True

if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: patch_ninja.py <rules_file_path>")
        sys.exit(1)
    
    success = patch_ninja_rules(sys.argv[1])
    # Always exit 0 to make this a safe/best-effort post-generation step
    sys.exit(0)

