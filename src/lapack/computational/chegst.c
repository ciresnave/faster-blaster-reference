/* CHEGST: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void chegst_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chegst: no-underscore C alias for Fortran-convention chegst_ */
FBR_EXPORT void chegst(int *info) {
    chegst_(info);
}
