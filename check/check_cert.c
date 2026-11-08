/* check_cert.c - checks a superderangement string and the lower-bound certificate for it.

   gcc -O2 -pthread -o check_cert check_cert.c
   ./check_cert n STRING CERT [THREADS]

   1. STRING: every derangement of 1..n occurs exactly once among its windows of n letters; prints the length.
   2. CERT: D+1 lines "u v" (the derangements in lexicographic order, then the dummy node). The gap cost c(d,e) is
      computed here from its definition: the least k >= 1 for which a string of length n+k starts with d, ends with e
      and has no derangement window strictly inside. The program checks u_i + v_j <= c(i,j) for every ordered pair
      i != j (the arcs to and from the dummy cost 0) and prints n + sum u + sum v. By weak duality of the assignment
      problem every valid string has at least that many letters (README.md). It also checks that no gap of STRING is
      shorter than c, which would mean that c is computed too high. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>

static int n, D;
static unsigned char (*P)[10];                     /* the derangements, lexicographic */

static int is_der(const unsigned char *w) {       /* w[0..n) letters 1..n: a permutation without fixed point */
    int seen = 0;
    for (int i = 0; i < n; i++) {
        int x = w[i];
        if (x < 1 || x > n || x == i + 1 || (seen >> x & 1)) return 0;
        seen |= 1 << x;
    }
    return 1;
}

static void gen(unsigned char *cur, int pos, int used) {   /* lexicographic order */
    if (pos == n) { memcpy(P[D++], cur, n); return; }
    for (int x = 1; x <= n; x++)
        if (!(used >> x & 1) && x != pos + 1) { cur[pos] = x; gen(cur, pos + 1, used | 1 << x); }
}

static int inner_ok(const unsigned char *w, int k) {      /* windows 1..k-1 of w (length n+k) are not derangements */
    for (int j = 1; j < k; j++) if (is_der(w + j)) return 0;
    return 1;
}

static int cost(const unsigned char *d, const unsigned char *e) {
    unsigned char w[40];
    for (int k = 1; k <= n; k++) {                         /* overlap n-k (k = n: plain concatenation) */
        if (memcmp(d + k, e, n - k)) continue;
        memcpy(w, d, n); memcpy(w + n, e + n - k, k);
        if (inner_ok(w, k)) return k;
    }
    for (int x = 1; x <= n; x++) {                          /* k = n + 1: one free letter */
        memcpy(w, d, n); w[n] = x; memcpy(w + n + 1, e, n);
        if (inner_ok(w, n + 1)) return n + 1;
    }
    return n + 2;                                           /* always possible (MODEL.md: xx with x != d1, e_n) */
}

/* the dual check over all ordered pairs, rows i = t, t + T, t + 2T, ... for thread t */
static struct { int N, T; long long *u, *v; } G;
typedef struct { int t; long long viol, arcs; } Part;
static pthread_mutex_t out_lock = PTHREAD_MUTEX_INITIALIZER;

static void *rows(void *arg) {
    Part *p = arg;
    for (int i = p->t; i < G.N; i += G.T)
        for (int j = 0; j < G.N; j++) {
            if (i == j) continue;
            int cij = (i == D || j == D) ? 0 : cost(P[i], P[j]);
            p->arcs++;
            if (G.u[i] + G.v[j] > cij) {
                pthread_mutex_lock(&out_lock);
                if (p->viol < 5) printf("violation i=%d j=%d u+v=%lld c=%d\n", i, j, G.u[i] + G.v[j], cij);
                pthread_mutex_unlock(&out_lock);
                p->viol++;
            }
        }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: check_cert n STRING CERT\n"); return 1; }
    n = atoi(argv[1]);
    if (n < 2 || n > 10) { fprintf(stderr, "n must be 2..10\n"); return 1; }
    long long dn = 0; for (int i = 2; i <= n; i++) dn = dn * i + (i % 2 ? -1 : 1);   /* !n: the number of derangements */
    P = malloc((size_t) dn * sizeof *P);
    unsigned char cur[10]; gen(cur, 0, 0);
    if (D != dn) { fprintf(stderr, "internal: %d derangements, expected %lld\n", D, dn); return 1; }
    printf("n = %d, derangements %d\n", n, D);
    /* 1. the string */
    FILE *f = fopen(argv[2], "rb"); static unsigned char s[1 << 24]; int L = 0, c;
    while ((c = fgetc(f)) != EOF)                        /* letters 1..9, and 0 for the letter 10 */
        if (c >= '1' && c <= '0' + (n < 10 ? n : 9)) s[L++] = c - '0';
        else if (c == '0' && n == 10) s[L++] = 10;
        else if (c != '\n' && c != '\r') { printf("foreign byte %d\n", c); return 1; }
    fclose(f);
    int *cnt = calloc(D, sizeof(int)), other = 0, prevp = -1, prevr = -1; long long under = 0, sumc = 0;
    for (int p = 0; p + n <= L; p++) {
        if (!is_der(s + p)) continue;
        int lo = 0, hi = D - 1, r = -1;                     /* binary search in the lexicographic list */
        while (lo <= hi) { int m = (lo + hi) / 2, q = memcmp(P[m], s + p, n); if (!q) { r = m; break; } if (q < 0) lo = m + 1; else hi = m - 1; }
        if (r < 0) { other++; continue; }
        cnt[r]++;
        if (prevr >= 0) {                                   /* the gap in the string can never be below c */
            int cc = cost(P[prevr], P[r]); sumc += cc;
            if (p - prevp < cc) under++;
        }
        prevp = p; prevr = r;
    }
    printf("gaps below the computed cost: %lld (must be 0); sum of c along the string's order %lld\n", under, sumc);
    int miss = 0, rep = 0;
    for (int i = 0; i < D; i++) { if (!cnt[i]) miss++; if (cnt[i] > 1) rep++; }
    printf("string length %d, missing %d, repeated %d, not found %d -> %s\n", L, miss, rep, other, (!miss && !rep && !other) ? "OK" : "FAIL");
    /* 2. the certificate */
    f = fopen(argv[3], "r"); int N = D + 1;
    long long *u = malloc(sizeof(long long) * N), *v = malloc(sizeof(long long) * N), su = 0;
    for (int i = 0; i < N; i++) if (fscanf(f, "%lld %lld", &u[i], &v[i]) != 2) { printf("certificate too short at %d\n", i); return 1; }
    if (fscanf(f, "%lld", &su) == 1) { printf("certificate has more than D+1 lines\n"); return 1; }
    fclose(f); su = 0;
    for (int i = 0; i < N; i++) su += u[i] + v[i];
    int T = argc > 4 ? atoi(argv[4]) : 1;                   /* optional 4th argument: threads */
    if (T < 1) T = 1;
    if (T > 64) T = 64;
    G.N = N; G.u = u; G.v = v; G.T = T;
    pthread_t th[64]; Part part[64];
    for (int t = 0; t < T; t++) { part[t].t = t; part[t].viol = part[t].arcs = 0; pthread_create(&th[t], NULL, rows, &part[t]); }
    long long viol = 0, arcs = 0;
    for (int t = 0; t < T; t++) { pthread_join(th[t], NULL); viol += part[t].viol; arcs += part[t].arcs; }
    printf("arcs %lld, violations %lld, sum u + v = %lld, lower bound n + sum = %lld\n", arcs, viol, su, su + n);
    return 0;
}
