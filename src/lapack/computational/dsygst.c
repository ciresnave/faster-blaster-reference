/* DSYGST: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dsygst_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dsygst: no-underscore C alias for Fortran-convention dsygst_ */
void dsygst(int *info) {
    dsygst_(info);
}
