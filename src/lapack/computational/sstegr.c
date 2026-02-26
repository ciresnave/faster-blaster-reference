/* SSTEGR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sstegr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sstegr: no-underscore C alias for Fortran-convention sstegr_ */
void sstegr(int *info) {
    sstegr_(info);
}
