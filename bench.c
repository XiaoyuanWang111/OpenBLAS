/* ns per call of xNRM2 (chained: each call needs the result of the call before) and of LAPACK routines that use it */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
double dnrm2_(int *, double *, int *), dznrm2_(int *, double *, int *);
float snrm2_(int *, float *, int *), scnrm2_(int *, float *, int *);
void dgeqp3_(), dgesdd_(), dgehrd_(), dgeev_(), zgeev_(), dgesvd_(), dsytrd_(), dgeqr2_();
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec * 1e9 + t.tv_nsec; }
static double *x; static float *y; static volatile double sink;
#define TIME(NAME, TYPE, V, COMP) \
static void time_##NAME(int n, int inc, int repeats) { \
	double chained = 1e99, free_ = 1e99, t; int q, r, calls = 2000000 / (n + 50) + 2, span = n * inc < 100000 ? 1021 : 1; \
	for (q = 0; q < repeats; q++) { TYPE s = 0; \
		t = now(); for (r = 0; r < calls; r++) { TYPE *p = V + COMP * (r % span); p[0] += s * (TYPE)1e-30; s = NAME##_(&n, p, &inc); } \
		t = (now() - t) / calls; sink += s; if (t < chained) chained = t; \
		t = now(); for (r = 0; r < calls; r++) s += NAME##_(&n, V + COMP * (r % span), &inc); \
		t = (now() - t) / calls; sink += s; if (t < free_) free_ = t; } \
	printf("%s_inc%d %d chained %.3f\n%s_inc%d %d independent %.3f\n", #NAME, inc, n, chained, #NAME, inc, n, free_); }
TIME(dnrm2, double, x, 1) TIME(dznrm2, double, x, 2) TIME(snrm2, float, y, 1) TIME(scnrm2, float, y, 2)
static void lapack(int repeats) {
	static const int sizes[] = {10, 20, 50, 100, 200, 500, 1000};
	static const char *names[] = {"dgeqr2", "dgeqp3", "dgehrd", "dsytrd", "dgesdd", "dgesvd", "dgeev", "zgeev"};
	int s, k, q, one = 1;
	for (s = 0; s < 7; s++) {
		int n = sizes[s], lw = 200 * n + 8 * n * n, info, i, *iw = malloc(8 * n * sizeof(int)), calls = n < 200 ? 20000 / (n * n) + 1 : 1, r;
		size_t nn = (size_t)n * n; double *a0 = malloc(16 * nn), *a = malloc(16 * nn), *u = malloc(16 * nn), *v = malloc(16 * nn), *w = malloc(8 * (size_t)lw * 2), *e = malloc(80 * n);
		for (i = 0; i < 2 * (int)nn; i++) a0[i] = rand() / (double)RAND_MAX - .5;
		for (k = 0; k < 8; k++) { double best = 1e99;
			for (q = 0; q < (n > 300 ? 3 : repeats); q++) { double total = 0;
				for (r = 0; r < calls; r++) { double t; memcpy(a, a0, 16 * nn); for (i = 0; i < n; i++) iw[i] = 0; t = now();
				switch (k) {
				case 0: dgeqr2_(&n, &n, a, &n, e, w, &info); break;
				case 1: dgeqp3_(&n, &n, a, &n, iw, e, w, &lw, &info); break;
				case 2: dgehrd_(&n, &one, &n, a, &n, e, w, &lw, &info); break;
				case 3: dsytrd_("L", &n, a, &n, e, e + n, e + 2 * n, w, &lw, &info, (size_t)1); break;
				case 4: dgesdd_("S", &n, &n, a, &n, e, u, &n, v, &n, w, &lw, iw, &info, (size_t)1); break;
				case 5: dgesvd_("N", "N", &n, &n, a, &n, e, u, &n, v, &n, w, &lw, &info, (size_t)1, (size_t)1); break;
				case 6: dgeev_("N", "V", &n, a, &n, e, e + n, u, &n, v, &n, w, &lw, &info, (size_t)1, (size_t)1); break;
				case 7: { int lz = lw / 2; zgeev_("N", "V", &n, a, &n, e, u, &n, v, &n, w, &lz, e + 2 * n, &info, (size_t)1, (size_t)1); break; }
				}
				total += now() - t; if (info) { printf("info %d\n", info); exit(1); } }
				if (total / calls < best) best = total / calls; }
			printf("%s %d chained %.1f\n", names[k], n, best); }
		free(a0); free(a); free(u); free(v); free(w); free(e); free(iw); } }
int main(int argc, char **argv) {
	static const int sizes[] = {2, 3, 4, 5, 6, 8, 11, 16, 23, 32, 50, 100, 200, 500, 1000, 2000, 5000, 20000, 100000, 1000000};
	int i, repeats = atoi(argv[2]); (void)argc;
	x = malloc(8 * 2100000); y = malloc(4 * 2100000);
	for (i = 0; i < 2100000; i++) y[i] = x[i] = rand() / (double)RAND_MAX - .5;
	if (argv[1][0] == 'l') { lapack(repeats); return 0; }
	for (i = 0; i < 20; i++) { time_dnrm2(sizes[i], 1, repeats); time_dznrm2(sizes[i], 1, repeats); time_snrm2(sizes[i], 1, repeats); time_scnrm2(sizes[i], 1, repeats); if (sizes[i] < 1000) time_dnrm2(sizes[i], 1000, repeats); }
	return 0;
}
