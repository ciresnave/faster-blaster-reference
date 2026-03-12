/* DORGR2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dorgr2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dorgr2: no-underscore C alias for Fortran-convention dorgr2_ */
FBR_EXPORT void dorgr2(int *info) {
    dorgr2_(info);
}
