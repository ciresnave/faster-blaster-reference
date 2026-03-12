/* ZGEQPF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgeqpf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgeqpf: no-underscore C alias for Fortran-convention zgeqpf_ */
FBR_EXPORT void zgeqpf(int *info) {
    zgeqpf_(info);
}
