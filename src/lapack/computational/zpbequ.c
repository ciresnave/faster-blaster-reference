/* ZPBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zpbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpbequ: no-underscore C alias for Fortran-convention zpbequ_ */
void zpbequ(int *info) {
    zpbequ_(info);
}
