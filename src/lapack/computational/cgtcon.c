/* CGTCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgtcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgtcon: no-underscore C alias for Fortran-convention cgtcon_ */
FBR_EXPORT void cgtcon(int *info) {
    cgtcon_(info);
}
