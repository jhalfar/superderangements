/* certcheck.c : checks a superderangement string and its lower-bound certificate, for n <= 11, without a cost
   matrix (costs are computed when needed).

   gcc -O2 -fopenmp -o certcheck certcheck.c
   OMP_NUM_THREADS=8 ./certcheck n CERT STRING [range|fast|full] [overlap]

   STRING: letters 1..9, then 0 for 10 and A for 11, whitespace ignored.  CERT: D+1 lines "u v" (the derangements
   in lexicographic order, then the dummy node).  The program checks u_i + v_j <= c(i,j) for every ordered pair
   i != j of the D+1 nodes (c = 0 to and from the dummy), prints n + sum u + sum v (a lower bound for every valid
   string, by weak duality of the assignment problem), then checks the string and compares its length with
   that bound.

   c(d,e) is the least k >= 1 such that a string of length n+k starts with d, ends with e and has no derangement
   window strictly inside (every derangement exactly once, OEIS A324145).  With "overlap", c is the plain overlap
   cost k0(d,e) = the least k with d[k..n) = e[0..n-k), else n, and the string may repeat derangements (the "at
   least once" variant).  Always c >= k0, since a gap k < n needs that overlap.

   Modes (all three check every pair): full computes c for every pair (slow from n = 10 on); fast computes c only
   where u_i + v_j > k0; range (the one to use for n >= 10) finds those pairs through the lexicographic ranges of
   derangements that start with a given suffix and a range-maximum tree of v, instead of scanning all columns. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static int n, D;
static char (*der)[11];

static void gen(char *cur, int pos, int used)
{
    if (pos == n) {
        memcpy(der[D++], cur, n);
        return;
    }
    for (int x = 0; x < n; x++)
        if (!(used >> x & 1) && x != pos) {
            cur[pos] = (char) x;
            gen(cur, pos + 1, used | 1 << x);
        }
}

static int isder(const char *w)
{
    int seen = 0;
    for (int i = 0; i < n; i++) {
        if (w[i] == i || (seen >> w[i] & 1)) return 0;
        seen |= 1 << w[i];
    }
    return 1;
}

static int okstr(const char *w, int L)
{
    for (int j = 1; j < L - n; j++)
        if (isder(w + j)) return 0;
    return 1;
}

/* "overlap": the "at least once" variant, c = k0 (it is also the shortest-path closure of the exact cost) */
static int plain;

static int cost(const char *d, const char *e)
{
    char w[32];
    if (plain) {
        int k = 1;
        while (k < n && memcmp(d + k, e, n - k)) k++;
        return k;
    }
    for (int k = 1; k <= n + 2; k++) {
        int L = n + k, nf = k > n ? k - n : 0, lim = 1;
        for (int t = 0; t < nf; t++) lim *= n;
        for (int f = 0; f < lim; f++) {
            memcpy(w, d, n);
            if (k < n) {
                if (memcmp(d + k, e, n - k)) break;
                memcpy(w + n, e + n - k, k);
            } else {
                int g = f;
                for (int t = 0; t < nf; t++) { w[n + t] = (char) (g % n); g /= n; }
                memcpy(w + n + nf, e, n);
            }
            if (okstr(w, L)) return k;
        }
    }
    return 1 << 20;
}

static long long *gv;
static int cmp_vdesc_cc(const void *x, const void *y)
{
    long long a = gv[*(const int *) x], b = gv[*(const int *) y];
    return a < b ? 1 : (a > b ? -1 : 0);
}

static int cmpder(const void *a, const void *b)
{
    return memcmp(a, b, n);
}

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: certcheck n CERT STRING [range|fast|full] [overlap]\n"); return 1; }
    n = atoi(argv[1]);
    if (n < 2 || n > 11) { fprintf(stderr, "n must be 2..11\n"); return 1; }
    int fast = 0, range = 0, step = 1;
    for (int a = 4; a < argc; a++) {
        if (!strcmp(argv[a], "fast")) fast = 1;
        else if (!strcmp(argv[a], "range")) range = 1;
        else if (!strcmp(argv[a], "overlap")) plain = 1;
        else if (strcmp(argv[a], "full")) { fprintf(stderr, "unknown option %s\n", argv[a]); return 1; }
    }
    der = malloc(sizeof(*der) * 15000000);
    char cur[11];
    gen(cur, 0, 0);
    int N = D + 1;
    long long *u = malloc(sizeof(long long) * N), *v = malloc(sizeof(long long) * N);
    FILE *f = fopen(argv[2], "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", argv[2]); return 1; }
    for (int i = 0; i < N; i++)
        if (fscanf(f, "%lld %lld", &u[i], &v[i]) != 2) { fprintf(stderr, "short certificate\n"); return 1; }
    fclose(f);
    long long sum = 0, vmax = -(1LL << 40);
    for (int i = 0; i < N; i++) { sum += u[i] + v[i]; if (i < D && v[i] > vmax) vmax = v[i]; }
    int nth = getenv("OMP_NUM_THREADS") ? atoi(getenv("OMP_NUM_THREADS")) : 4;
    omp_set_num_threads(nth);
    long long viol = 0;
    double t0 = omp_get_wtime();
    /* dummy row and column: c = 0 */
    for (int j = 0; j < D; j++) if (u[D] + v[j] > 0) viol++;
    for (int i = 0; i < D; i++) if (u[i] + v[D] > 0) viol++;
    long long nexact = 0;
    if (range) {
        /* For row i and k < n, the columns e with e[0..n-k) = d[k..n) form one lexicographic range R_k; c >= k0 =
           least such k (n if none).  A pair with u_i + v_j > k0 is found as j in R_{k0} with v_j > k0 - u_i (range
           max tree), or for k0 = n among the columns with v_j > n - u_i (sorted by v); every pair found gets the
           exact cost.  All other pairs satisfy u_i + v_j <= k0 <= c. */
        int SZ = 1;
        while (SZ < D) SZ <<= 1;
        long long *tr = malloc(sizeof(long long) * 2 * SZ);
        for (int j = 0; j < SZ; j++) tr[SZ + j] = j < D ? v[j] : -(1LL << 50);
        for (int x = SZ - 1; x >= 1; x--) tr[x] = tr[2 * x] > tr[2 * x + 1] ? tr[2 * x] : tr[2 * x + 1];
        int *ord = malloc(sizeof(int) * D);
        for (int j = 0; j < D; j++) ord[j] = j;
        gv = v;
        qsort(ord, D, sizeof(int), cmp_vdesc_cc);
#pragma omp parallel for schedule(dynamic, 64) reduction(+:viol, nexact)
        for (int i = 0; i < D; i += step) {
            int stk[128], sp;
            for (int k = 1; k < n; k++) {
                int m = n - k, lo = 0, hi = D;
                while (lo < hi) { int mid = (lo + hi) / 2; if (memcmp(der[mid], der[i] + k, m) < 0) lo = mid + 1; else hi = mid; }
                int a = lo;
                lo = a; hi = D;
                while (lo < hi) { int mid = (lo + hi) / 2; if (memcmp(der[mid], der[i] + k, m) <= 0) lo = mid + 1; else hi = mid; }
                int b = lo;
                if (a >= b) continue;
                long long thr = k - u[i];
                /* iterative descent over nodes covering [a, b) with tr > thr */
                sp = 0;
                stk[sp++] = 1;
                int nodelo[128], nodehi[128];
                nodelo[0] = 0; nodehi[0] = SZ;
                while (sp > 0) {
                    sp--;
                    int x = stk[sp], nl = nodelo[sp], nr = nodehi[sp];
                    if (nr <= a || b <= nl || tr[x] <= thr) continue;
                    if (nr - nl == 1) {
                        int j = nl;
                        if (j == i) continue;
                        int kk = 1;
                        while (kk < n && memcmp(der[i] + kk, der[j], n - kk)) kk++;
                        if (kk != k) continue;
                        nexact++;
                        if (u[i] + v[j] > cost(der[i], der[j])) viol++;
                        continue;
                    }
                    int mid = (nl + nr) / 2;
                    stk[sp] = 2 * x; nodelo[sp] = nl; nodehi[sp] = mid; sp++;
                    stk[sp] = 2 * x + 1; nodelo[sp] = mid; nodehi[sp] = nr; sp++;
                }
            }
            for (int p = 0; p < D && v[ord[p]] > n - u[i]; p++) {
                int j = ord[p];
                if (j == i) continue;
                int kk = 1;
                while (kk < n && memcmp(der[i] + kk, der[j], n - kk)) kk++;
                if (kk != n) continue;
                nexact++;
                if (u[i] + v[j] > cost(der[i], der[j])) viol++;
            }
        }
    } else
#pragma omp parallel for schedule(dynamic, 16) reduction(+:viol, nexact)
    for (int i = 0; i < D; i += step)
        for (int j = 0; j < D; j++) {
            if (j == i) continue;
            long long need = u[i] + v[j];
            if (fast) {
                if (need <= 1) continue;
                int k = 1;
                while (k < n && memcmp(der[i] + k, der[j], n - k)) k++;
                if (need <= k) continue;
            }
            nexact++;
            if (need > cost(der[i], der[j])) viol++;
        }
    printf("mode %s%s, exact cost evaluations %lld\n", range ? "range" : fast ? "fast" : "full", plain ? " overlap" : "", nexact);
    printf("n = %d, D = %d: %lld ordered pairs checked (%lld real pairs; see the mode line for how c was used), %lld violations, "
           "%.0f s\n", n, D, (long long) N * (N - 1), (long long) D * (D - 1), viol, omp_get_wtime() - t0);
    printf("dual value sum u + v = %lld -> lower bound %lld\n", sum, sum + n);
    fflush(stdout);
    f = fopen(argv[3], "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", argv[3]); return 1; }
    fseek(f, 0, SEEK_END);
    long fsz = ftell(f);
    fseek(f, 0, SEEK_SET);
    char *s = malloc(fsz + 1);
    int L = 0, ch;
    while ((ch = fgetc(f)) != EOF)
        if (ch >= '1' && ch <= '9' && ch < '1' + n) s[L++] = (char) (ch - '1');
        else if (ch == '0' && n >= 10) s[L++] = 9;
        else if (ch == 'A' && n >= 11) s[L++] = 10;
        else if (ch > ' ') { fprintf(stderr, "bad letter\n"); return 1; }
    fclose(f);
    int *seen = calloc(D, sizeof(int)), found = 0, rep = 0;
    for (int p = 0; p + n <= L; p++)
        if (isder(s + p)) {
            char *q = bsearch(s + p, der, D, sizeof(*der), cmpder);
            int r = (int) ((char (*)[11]) q - der);
            if (seen[r]++) rep++; else found++;
        }
    printf("string length %d, derangements found %d of %d, repeated %d\n", L, found, D, rep);
    if (viol == 0 && found == D && (rep == 0 || plain) && L == sum + n)
        printf("CERTIFIED%s: length %d equals the lower bound\n", plain ? " (at least once, repeats allowed)" : "", L);
    return 0;
}
