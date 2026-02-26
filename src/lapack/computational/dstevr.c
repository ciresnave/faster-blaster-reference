/* DSTEVR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dstevr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dstevr: no-underscore C alias for Fortran-convention dstevr_ */
void dstevr(int *info) {
    dstevr_(info);
}
