// Folds FILE_DEDISP at the period of each candidate of FILE_CAND (P = T_OBS / k),
// writes DIR_PROFILES/profile_k<k>_h<h>.csv, then refines the period of the best one.
#include <stdio.h>
#include <stdlib.h>
#include <errno.h>
#include <sys/stat.h>
#include "config.h"
#include "fold_lib.h"
#include "io_lib.h"

int main(void)
{
    int     ret = 1;
    char    path[64];
    Cand    cand[N_FOLD];
    Profile p;
    double *x = calloc(N_UTIL, sizeof(double));

    if (!x){
        fprintf(stderr, "Error: out of memory\n");
        goto cleanup;
    }

    if (read_series(FILE_DEDISP, x) != 0) goto cleanup;

    int n_cand = read_candidates(FILE_CAND, cand, N_FOLD);
    if (n_cand <= 0) goto cleanup;

    if (mkdir(DIR_PROFILES, 0755) != 0 && errno != EEXIST){
        perror(DIR_PROFILES);
        goto cleanup;
    }

    // ---- Every candidate, at P = T_OBS / k ----------------------------------
    for (int i = 0; i < n_cand; i++){
        double P = period_from_k(cand[i].k);
        fold(x, N_UTIL, P, &p);
        profile_snr(&p);

        snprintf(path, sizeof(path), DIR_PROFILES "/profile_k%d_h%d.csv", cand[i].k, cand[i].h);
        if (write_profile(path, &p) != 0) goto cleanup;

        printf("h=%2d  k=%4d  P=%.6f s  score=%7.2f  SNR=%6.1f\n",
               cand[i].h, cand[i].k, P, cand[i].score, p.snr);
    }

    // ---- Period refinement of the best candidate ----------------------------
    double best_P = refine_period(x, N_UTIL, cand[0].k, &p);
    printf("Refined candidate 0 (k=%d): P = %.8f s, SNR = %.1f\n", cand[0].k, best_P, p.snr);

    snprintf(path, sizeof(path), DIR_PROFILES "/profile_refined.csv");
    if (write_profile(path, &p) != 0) goto cleanup;

    ret = 0;

cleanup:
    free(x);
    return ret;
}
