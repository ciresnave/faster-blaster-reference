/* DPBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpbrfs: no-underscore C alias for Fortran-convention dpbrfs_ */
FBR_EXPORT void dpbrfs(int *info) {
    dpbrfs_(info);
}
