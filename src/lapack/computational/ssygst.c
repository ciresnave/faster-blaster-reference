/* SSYGST: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ssygst_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ssygst: no-underscore C alias for Fortran-convention ssygst_ */
FBR_EXPORT void ssygst(int *info) {
    ssygst_(info);
}
