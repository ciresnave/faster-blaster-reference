/* CGEQPF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgeqpf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgeqpf: no-underscore C alias for Fortran-convention cgeqpf_ */
FBR_EXPORT void cgeqpf(int *info) {
    cgeqpf_(info);
}
