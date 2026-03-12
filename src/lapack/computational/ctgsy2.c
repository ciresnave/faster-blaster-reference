/* CTGSY2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctgsy2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgsy2: no-underscore C alias for Fortran-convention ctgsy2_ */
FBR_EXPORT void ctgsy2(int *info) {
    ctgsy2_(info);
}
