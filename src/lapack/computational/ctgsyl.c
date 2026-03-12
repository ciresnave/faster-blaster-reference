/* CTGSYL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctgsyl_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgsyl: no-underscore C alias for Fortran-convention ctgsyl_ */
FBR_EXPORT void ctgsyl(int *info) {
    ctgsyl_(info);
}
