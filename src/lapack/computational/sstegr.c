/* SSTEGR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sstegr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sstegr: no-underscore C alias for Fortran-convention sstegr_ */
FBR_EXPORT void sstegr(int *info) {
    sstegr_(info);
}
