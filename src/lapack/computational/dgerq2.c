/* DGERQ2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dgerq2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgerq2: no-underscore C alias for Fortran-convention dgerq2_ */
FBR_EXPORT void dgerq2(int *info) {
    dgerq2_(info);
}
