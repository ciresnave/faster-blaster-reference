/* SLABRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void slabrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* slabrd: no-underscore C alias for Fortran-convention slabrd_ */
FBR_EXPORT void slabrd(int *info) {
    slabrd_(info);
}
