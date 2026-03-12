/* ZGEQP3: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgeqp3_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgeqp3: no-underscore C alias for Fortran-convention zgeqp3_ */
FBR_EXPORT void zgeqp3(int *info) {
    zgeqp3_(info);
}
