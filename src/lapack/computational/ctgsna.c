/* CTGSNA: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctgsna_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgsna: no-underscore C alias for Fortran-convention ctgsna_ */
FBR_EXPORT void ctgsna(int *info) {
    ctgsna_(info);
}
