"""Fix LAPACK_AUX decorator placement in auxiliary files"""
import os
import glob

aux_dir = r"C:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\lapack\auxiliary"
files = glob.glob(os.path.join(aux_dir, "*.c"))

fixed_count = 0
for filepath in files:
    try:
        with open(filepath, 'r') as f:
            content = f.read()
        
        # Fix standalone LAPACK_AUX on its own line
        if '\nLAPACK_AUX\n' in content:
            # Replace standalone LAPACK_AUX with inline version
            import re
            content = re.sub(r'\nLAPACK_AUX\n(\w+)', r'\nLAPACK_AUX \1', content)
            
            with open(filepath, 'w') as f:
                f.write(content)
            fixed_count += 1
            print(f"Fixed: {os.path.basename(filepath)}")
    except Exception as e:
        print(f"Error processing {filepath}: {e}")

print(f"\nFixed {fixed_count} files")

