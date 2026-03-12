/* ZSYGST: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsygst_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsygst: no-underscore C alias for Fortran-convention zsygst_ */
FBR_EXPORT void zsygst(int *info) {
    zsygst_(info);
}
