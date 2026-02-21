#!/usr/bin/env python3
"""
Convert files that call unimplemented functions into proper stubs.
"""

import os
from pathlib import Path

BASE = Path(r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src")

# Files that need to be stubbed because they call functions that don't exist
FILES_TO_STUB = [
    "dgeev.c",
    "dgesvd.c",
    "dgees.c",
    "dgtsvx.c",
    "dlarfb.c",
]

STUB_TEMPLATE = '''/* {name} - {desc} */
#include <stddef.h>
#include <blas_reference.h>

LAPACK_KERNEL void {name}_({params})
{{
    {void_params}
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {{
        *info = -999;  /* Not yet implemented */
    }}
}}
'''

def create_stub(name, desc, params):
    """Create a stub file"""
    # Generate void casts for all parameters except info
    param_names = []
    for param in params.split(','):
        param = param.strip()
        if not param or 'info' in param:
            continue
        # Extract parameter name
        parts = param.split()
        if len(parts) >= 2:
            pname = parts[-1].strip('*')
            param_names.append(f"(void){pname};")
    
    void_params = ' '.join(param_names) if param_names else "/* No parameters to void */"
    
    return STUB_TEMPLATE.format(
        name=name,
        desc=desc,
        params=params,
        void_params=void_params
    )

def stub_file(filepath, name):
    """Replace file with stub"""
    # Guess parameters from common LAPACK patterns
    if "geev" in name:
        desc = "Eigenvalue decomposition"
        params = "const char *jobvl, const char *jobvr, const int *n, double *A, const int *lda, double *wr, double *wi, double *VL, const int *ldvl, double *VR, const int *ldvr, double *work, const int *lwork, int *info"
    elif "gesvd" in name:
        desc = "Singular value decomposition"
        params = "const char *jobu, const char *jobvt, const int *m, const int *n, double *A, const int *lda, double *S, double *U, const int *ldu, double *VT, const int *ldvt, double *work, const int *lwork, int *info"
    elif "gees" in name:
        desc = "Schur decomposition"
        params = "const char *jobvs, const char *sort, void *select, const int *n, double *A, const int *lda, int *sdim, double *wr, double *wi, double *VS, const int *ldvs, double *work, const int *lwork, int *bwork, int *info"
    elif "gtsvx" in name:
        desc = "Tridiagonal system solve with factorization"
        params = "char *fact, char *trans, int *n, int *nrhs, double *DL, double *D, double *DU, double *DLF, double *DF, double *DUF, double *DU2, int *ipiv, double *B, int *ldb, double *X, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info"
    elif "larfb" in name:
        desc = "Apply block Householder reflector"
        params = "char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double *V, int *ldv, double *T, int *ldt, double *C, int *ldc, double *work, int *ldwork"
    else:
        desc = "LAPACK operation"
        params = "int *info"
    
    content = create_stub(name, desc, params)
    
    with open(filepath, 'w') as f:
        f.write(content)

def main():
    """Stub out problematic files"""
    comp_dir = BASE / "lapack" / "computational"
    
    stubbed = []
    
    for filename in FILES_TO_STUB:
        filepath = comp_dir / filename
        if not filepath.exists():
            print(f"Warning: {filename} not found")
            continue
        
        name = filename.replace('.c', '')
        stub_file(filepath, name)
        stubbed.append(filename)
        print(f"Stubbed {filename}")
    
    print(f"\nStubbed {len(stubbed)} files")

if __name__ == '__main__':
    main()

