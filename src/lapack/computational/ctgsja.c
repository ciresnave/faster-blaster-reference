/* CTGSJA: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctgsja_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgsja: no-underscore C alias for Fortran-convention ctgsja_ */
FBR_EXPORT void ctgsja(int *info) {
    ctgsja_(info);
}
