/* SSTEVR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sstevr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sstevr: no-underscore C alias for Fortran-convention sstevr_ */
FBR_EXPORT void sstevr(int *info) {
    sstevr_(info);
}
