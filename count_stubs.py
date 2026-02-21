import os

# Count stub vs implementation files
computational_dir = r"C:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\lapack\computational"
stub_count = 0
impl_count = 0
stub_files = []
impl_files = []

for filename in os.listdir(computational_dir):
    if filename.endswith('.c'):
        filepath = os.path.join(computational_dir, filename)
        with open(filepath, 'r') as f:
            content = f.read()
            # Check if it's a stub (contains "info = -999" or "not yet implemented")
            if 'info = -999' in content or 'not yet implemented' in content:
                stub_count += 1
                stub_files.append(filename)
            else:
                impl_count += 1
                impl_files.append(filename)

print(f"Total files: {stub_count + impl_count}")
print(f"Stub files: {stub_count}")
print(f"Implementation files: {impl_count}")
print(f"\nFirst 30 implementation files:")
for f in sorted(impl_files)[:30]:
    print(f"  {f}")
print(f"\nLast 10 implementation files:")
for f in sorted(impl_files)[-10:]:
    print(f"  {f}")

