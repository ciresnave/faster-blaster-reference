/* SORGR2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sorgr2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sorgr2: no-underscore C alias for Fortran-convention sorgr2_ */
FBR_EXPORT void sorgr2(int *info) {
    sorgr2_(info);
}
