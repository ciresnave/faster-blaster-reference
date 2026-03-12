/* CGEQP3: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgeqp3_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgeqp3: no-underscore C alias for Fortran-convention cgeqp3_ */
FBR_EXPORT void cgeqp3(int *info) {
    cgeqp3_(info);
}
