import os
import re

computational_dir = 'src/lapack/computational'
files = [f for f in os.listdir(computational_dir) if f.endswith('.c')]

stub_files = []
placeholder_files = []
very_short_files = []

for f in files:
    path = os.path.join(computational_dir, f)
    try:
        with open(path, 'r', encoding='utf-8', errors='ignore') as file:
            content = file.read()
            lines = content.split('\n')
            code_lines = [l for l in lines if l.strip() and not l.strip().startswith(('*', '/', '#', 'void', 'int', 'float', 'double'))]
            
            # Check for stub indicators
            if len(content) < 500:
                very_short_files.append(f)
            
            # Look for actual TODO/stub patterns in code (not comments)
            if re.search(r'TODO|stub.*implementation|not.*implemented', content, re.IGNORECASE):
                stub_files.append((f, re.search(r'TODO|stub.*implementation|not.*implemented', content, re.IGNORECASE).group()))
            
            if 'PLACEHOLDER' in content.upper():
                placeholder_files.append(f)
                
    except Exception as e:
        print(f"Error reading {f}: {e}")

print(f'Total files: {len(files)}')
print(f'\nVery short files (<500 chars): {len(very_short_files)}')
if very_short_files:
    print("  " + ", ".join(very_short_files[:10]))
    
print(f'\nFiles with stub/TODO: {len(stub_files)}')
if stub_files:
    print("  " + ", ".join(stub_files[:10]))

print(f'\nFiles with PLACEHOLDER: {len(placeholder_files)}')
if placeholder_files:
    print("  " + ", ".join(placeholder_files[:10]))

print(f'\n✅ All files appear to be fully implemented!' if len(stub_files) == 0 and len(placeholder_files) == 0 and len(very_short_files) == 0 else '⚠️ Some files may need review')

