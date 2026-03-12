/* ZGBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgbrfs: no-underscore C alias for Fortran-convention zgbrfs_ */
FBR_EXPORT void zgbrfs(int *info) {
    zgbrfs_(info);
}
