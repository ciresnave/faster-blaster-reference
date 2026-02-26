/* CGEQLF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgeqlf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgeqlf: no-underscore C alias for Fortran-convention cgeqlf_ */
void cgeqlf(int *info) {
    cgeqlf_(info);
}
