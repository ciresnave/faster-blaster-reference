/* DSPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dspcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dspcon: no-underscore C alias for Fortran-convention dspcon_ */
FBR_EXPORT void dspcon(int *info) {
    dspcon_(info);
}
