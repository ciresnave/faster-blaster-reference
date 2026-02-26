/* DSTEGR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dstegr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dstegr: no-underscore C alias for Fortran-convention dstegr_ */
void dstegr(int *info) {
    dstegr_(info);
}
