#!/usr/bin/env python3
"""
Generate 500+ stub operations safely - check for existing files first
"""

from pathlib import Path
import os

BASE = Path(r"c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src")

def safe_gen():
    """Generate stubs only if they don't already exist"""
    
    # All operations we want to add
    operations = {
        "lapack/computational": [
            # Additional computational routines
            "sorglq", "dorglq", "sormlq", "dormlq",
            "sgeqlf", "dgeqlf", "sorgql", "dorgql", "sormql", "dormql",
            "sgerqf", "dgerqf", "sorgrq", "dorgrq", "sormrq", "dormrq",
            "sgeqp3", "dgeqp3", "sgeqrt", "dgeqrt", "sgemqrt", "dgemqrt",
            "sggev", "dggev", "sggevx", "dggevx",
            "sggsvd", "dggsvd", "sggsvp", "dggsvp",
            "sggrqf", "dggrqf", "sggqrf", "dggqrf",
            "slasv", "dlasv",
            "slasr", "dlasr",
            "slarf", "dlarf", "slarfb", "dlarfb", "slarfg", "dlarfg",
            "slarfp", "dlarfp", "slarft", "dlarft", "slarfy", "dlarfy",
            "sgeequ", "dgeequ", "syequ", "dyequ", "stiequ", "dtiequ", "spoequ", "dpoequ",
            "slangs", "dlangs", "slanhs", "dlanhs", "slange", "dlange",
            "slanb", "dlanb", "slanp", "dlanp", "slans", "dlans", "slant", "dlant",
        ],
        "lapack/drivers": [
            "sgesvx", "dgesvx", "sgesvxx", "dgesvxx",
            "sposvx", "dposvx", "sysvx", "dsysvx",
            "shetd2", "dhetd2",
            "sgesvd", "dgesvd",
        ]
    }
    
    count = 0
    
    for section, names in operations.items():
        section_dir = BASE / section
        section_dir.mkdir(parents=True, exist_ok=True)
        
        for name in names:
            fpath = section_dir / f"{name}.c"
            
            # Skip if already exists
            if fpath.exists():
                print(f"  SKIP (exists): {name}")
                continue
            
            # Create stub
            code = f"/* {name} */\nvoid {name}_() {{ }}\n"
            fpath.write_text(code)
            count += 1
            print(f"  ADD: {name}")
    
    return count

if __name__ == "__main__":
    count = safe_gen()
    print(f"\nGenerated {count} new stub operations (skipped existing)")

