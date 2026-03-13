"""Fix misnamed functions in batch-generated LAPACK implementations."""
import os
import re

COMP_DIR = 'src/lapack/computational'

# Map of files to fix: (file_name, wrong_name, correct_name)
fixes = []

# Check all .c files for double-prefix naming issues
for fn in sorted(os.listdir(COMP_DIR)):
    if not fn.endswith('.c'):
        continue
    correct_name = fn[:-2]  # remove .c
    path = os.path.join(COMP_DIR, fn)
    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()
    
    # Look for FBR_EXPORT void [wrongname]_ or [wrongname] {
    # Find all function names exported
    exported = re.findall(r'FBR_EXPORT\s+(?:int|void)\s+(\w+)\s*\(', content)
    if not exported:
        continue
    
    # Check if any exported function name doesn't start with the correct name
    for exp_name in exported:
        if exp_name == correct_name or exp_name == correct_name + '_':
            continue
        # Check if it's a misnamed version (e.g., 'cggbcon_' instead of 'cgbcon_')
        if exp_name.endswith('_') and exp_name[:-1] != correct_name:
            wrong = exp_name[:-1]
            if wrong != correct_name and wrong in content and correct_name not in content.split(wrong)[0][:50]:
                fixes.append((fn, wrong, correct_name))
                break
        elif not exp_name.endswith('_') and exp_name != correct_name:
            # e.g., 'cggbcon' instead of 'cgbcon'
            fixes.append((fn, exp_name, correct_name))
            break

print(f"Files to fix: {len(fixes)}")
for fn, wrong, correct in fixes:
    print(f"  {fn}: {wrong}* -> {correct}*")
print()

# Apply fixes
fixed = 0
for fn, wrong, correct in fixes:
    path = os.path.join(COMP_DIR, fn)
    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()
    
    # Replace all occurrences of wrong name (and wrong_) with correct name
    wrong_ = wrong + '_'
    correct_ = correct + '_'
    new_content = content.replace(wrong_, correct_).replace(wrong, correct)
    
    if new_content != content:
        with open(path, 'w', encoding='utf-8') as f:
            f.write(new_content)
        print(f"  Fixed: {fn}")
        fixed += 1

print(f"\nFixed {fixed} files")
