/* ZGGHRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgghrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgghrd: no-underscore C alias for Fortran-convention zgghrd_ */
FBR_EXPORT void zgghrd(int *info) {
    zgghrd_(info);
}
