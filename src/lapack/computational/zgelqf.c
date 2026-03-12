/* ZGELQF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgelqf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgelqf: no-underscore C alias for Fortran-convention zgelqf_ */
FBR_EXPORT void zgelqf(int *info) {
    zgelqf_(info);
}
