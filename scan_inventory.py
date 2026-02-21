#!/usr/bin/env python3
"""
Scan all source files and generate operation_inventory.csv with current status
"""

import os
import csv
from pathlib import Path

def categorize_file(path):
    """Determine category based on file path"""
    path_str = str(path).lower()
    if 'blas/level1' in path_str or 'blas\\level1' in path_str:
        return 'BLAS L1'
    elif 'blas/level2' in path_str or 'blas\\level2' in path_str:
        return 'BLAS L2'
    elif 'blas/level3' in path_str or 'blas\\level3' in path_str:
        return 'BLAS L3'
    elif 'lapack/auxiliary' in path_str or 'lapack\\auxiliary' in path_str:
        return 'LAPACK Aux'
    elif 'lapack/computational' in path_str or 'lapack\\computational' in path_str:
        return 'LAPACK Comp'
    elif 'lapack/drivers' in path_str or 'lapack\\drivers' in path_str:
        return 'LAPACK Driver'
    elif 'utils' in path_str:
        return 'Utils'
    else:
        return 'Other'

def is_stub(filepath):
    """Check if file is a stub by examining content"""
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            content = f.read()
            lines = content.strip().split('\n')
            
            # Count non-empty, non-comment lines
            code_lines = 0
            for line in lines:
                stripped = line.strip()
                if stripped and not stripped.startswith('//') and not stripped.startswith('/*') and not stripped.startswith('*'):
                    code_lines += 1
            
            # If very few code lines, it's likely a stub
            if code_lines < 5:
                return True
                
            # Check for stub indicators
            if 'Placeholder' in content or 'TODO' in content or 'STUB' in content:
                return True
                
            # If file is very small (< 200 bytes), likely a stub
            if len(content) < 200:
                return True
                
            return False
    except:
        return True  # If we can't read it, assume stub

def scan_source_files():
    """Scan all C source files and collect inventory"""
    src_dir = Path('src')
    if not src_dir.exists():
        print("Error: src directory not found")
        return []
    
    inventory = []
    
    for c_file in src_dir.rglob('*.c'):
        rel_path = c_file.relative_to(src_dir)
        category = categorize_file(rel_path)
        
        stats = c_file.stat()
        size = stats.st_size
        
        # Count lines
        try:
            with open(c_file, 'r', encoding='utf-8') as f:
                lines = len(f.readlines())
        except:
            lines = 0
        
        # Determine status
        status = 'STUB' if is_stub(c_file) else 'COMPLETE'
        
        inventory.append({
            'Path': str(rel_path.parent) if rel_path.parent != Path('.') else '',
            'Filename': c_file.name,
            'Category': category,
            'Status': status,
            'Size': size,
            'Lines': lines
        })
    
    return sorted(inventory, key=lambda x: (x['Category'], x['Filename']))

def main():
    print("Scanning source files...")
    inventory = scan_source_files()
    
    if not inventory:
        print("No files found!")
        return
    
    # Write CSV
    csv_file = 'operation_inventory.csv'
    with open(csv_file, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=['Path', 'Filename', 'Category', 'Status', 'Size', 'Lines'])
        writer.writeheader()
        writer.writerows(inventory)
    
    # Print summary
    total = len(inventory)
    complete = sum(1 for x in inventory if x['Status'] == 'COMPLETE')
    stubs = sum(1 for x in inventory if x['Status'] == 'STUB')
    
    print(f"\n✅ Generated {csv_file}")
    print(f"\nTotal files: {total}")
    print(f"Complete: {complete} ({100*complete/total:.1f}%)")
    print(f"Stubs: {stubs} ({100*stubs/total:.1f}%)")
    
    # Summary by category
    print("\nBy Category:")
    categories = {}
    for item in inventory:
        cat = item['Category']
        if cat not in categories:
            categories[cat] = {'total': 0, 'complete': 0}
        categories[cat]['total'] += 1
        if item['Status'] == 'COMPLETE':
            categories[cat]['complete'] += 1
    
    for cat in sorted(categories.keys()):
        stats = categories[cat]
        pct = 100 * stats['complete'] / stats['total']
        print(f"  {cat:15} : {stats['complete']:4}/{stats['total']:4} ({pct:5.1f}%)")

if __name__ == '__main__':
    main()

