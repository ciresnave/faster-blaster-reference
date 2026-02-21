import os

computational_dir = 'src/lapack/computational'
files = [f for f in os.listdir(computational_dir) if f.endswith('.c')]

very_short_files = []
minimal_stubs = []  # Files that only set info=0 and return

for f in files:
    path = os.path.join(computational_dir, f)
    try:
        with open(path, 'r', encoding='utf-8', errors='ignore') as file:
            content = file.read()
            size = len(content)
            
            if size < 500:
                very_short_files.append((f, size))
                
                # Check if it's a minimal stub (just sets info and returns)
                lines = [l.strip() for l in content.split('\n') if l.strip() and not l.strip().startswith(('*', '/', '#'))]
                code_lines = [l for l in lines if l and not l.startswith('void') and not l.startswith('int') and not l.startswith('float') and not l.startswith('double') and not l.startswith('char') and not l.startswith('const')]
                
                if len(code_lines) < 10 or ('*info = 0' in content and content.count('{') < 3):
                    minimal_stubs.append((f, size, len(code_lines)))
                
    except Exception as e:
        print(f"Error reading {f}: {e}")

print(f'Total files: {len(files)}')
print(f'\n=== Very short files (<500 chars): {len(very_short_files)} ===')

print(f'\n=== Minimal stubs (likely incomplete): {len(minimal_stubs)} ===')
if minimal_stubs:
    print('\nThese files may need full implementation:')
    for f, size, code_lines in sorted(minimal_stubs, key=lambda x: x[1]):
        print(f'  {f:20s} - {size:3d} bytes, {code_lines:2d} code lines')
else:
    print('✅ No minimal stubs found!')

# Sample a few short files to inspect
print(f'\n=== Sample of short files ===')
for f, size in sorted(very_short_files, key=lambda x: x[1])[:15]:
    print(f'  {f:20s} - {size:3d} bytes')

