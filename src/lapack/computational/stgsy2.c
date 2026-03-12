/* STGSY2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void stgsy2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stgsy2: no-underscore C alias for Fortran-convention stgsy2_ */
FBR_EXPORT void stgsy2(int *info) {
    stgsy2_(info);
}
