"""Add blas_reference.h include to auxiliary files missing it"""
import os
import glob

aux_dir = r"C:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\lapack\auxiliary"
files = glob.glob(os.path.join(aux_dir, "*.c"))

fixed_count = 0
for filepath in files:
    try:
        with open(filepath, 'r') as f:
            lines = f.readlines()
        
        # Check if blas_reference.h is already included
        has_include = any('blas_reference.h' in line for line in lines)
        has_lapack_aux = any('LAPACK_AUX' in line for line in lines)
        
        if has_lapack_aux and not has_include:
            # Find first #include or first non-comment line
            insert_pos = 0
            for i, line in enumerate(lines):
                if line.strip().startswith('#include'):
                    insert_pos = i + 1
                    break
                elif line.strip() and not line.strip().startswith('/*') and not line.strip().startswith('*') and not line.strip().startswith('//'):
                    insert_pos = i
                    break
            
            # Insert include
            lines.insert(insert_pos, '#include <blas_reference.h>\n')
            
            with open(filepath, 'w') as f:
                f.writelines(lines)
            fixed_count += 1
            print(f"Added include to: {os.path.basename(filepath)}")
    except Exception as e:
        print(f"Error processing {filepath}: {e}")

print(f"\nFixed {fixed_count} files")

