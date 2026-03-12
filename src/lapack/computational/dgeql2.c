/* DGEQL2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dgeql2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgeql2: no-underscore C alias for Fortran-convention dgeql2_ */
FBR_EXPORT void dgeql2(int *info) {
    dgeql2_(info);
}
