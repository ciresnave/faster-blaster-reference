/* CGECON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgecon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgecon: no-underscore C alias for Fortran-convention cgecon_ */
void cgecon(int *info) {
    cgecon_(info);
}
