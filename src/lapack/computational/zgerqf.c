/* ZGERQF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgerqf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgerqf: no-underscore C alias for Fortran-convention zgerqf_ */
void zgerqf(int *info) {
    zgerqf_(info);
}
