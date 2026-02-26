/* CTGSEN: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctgsen_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgsen: no-underscore C alias for Fortran-convention ctgsen_ */
void ctgsen(int *info) {
    ctgsen_(info);
}
