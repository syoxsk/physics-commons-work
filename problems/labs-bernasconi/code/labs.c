/*
 * labs.c - our own memetic tabu search for low-autocorrelation binary sequences.
 *
 * Energy: C_k = sum_{i=0}^{n-k-1} s_i s_{i+k},  E = sum_{k=1}^{n-1} C_k^2,  F = n^2 / (2E).
 *
 * Modes
 *   free  : every spin is a variable; a move flips one spin.
 *   skew  : n odd, n = 2c+1; s_{c+j} = (-1)^j s_{c-j}. Variables are s_0..s_c; a move flips
 *           s_j and its mirror s_{2c-j} (only s_c for j = c). For such sequences C_k = 0 for odd k.
 *   skew2free : skew for --switch seconds, then free on the same population.
 *
 * Method (written by us from the general idea of memetic algorithms with tabu search as
 * described in the literature's method prose; no published sequences or solver code used):
 *   population of P sequences; each generation makes a child by uniform crossover of two
 *   tournament-selected parents (prob 0.9) or by copying one, mutates each variable with
 *   probability 1/m, improves it by tabu search, and replaces the worst member if the child
 *   is better and not a duplicate.
 *
 * Usage:
 *   labs -n 527 -mode skew2free -switch 120 -time 600 -seed 1 -out run1 [-init file] [-pop 40]
 *   labs -verify -n 101 -seed 3        (checks incremental energy against direct computation)
 *
 * Output: <out>.best (bits and energy of the best sequence), <out>.pop (population, one bit
 * string per line, for resuming with -init), log lines on stdout.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#include <math.h>

static int n, c_mid, skew_mode, fixed_b = 0;
static double t0;

static double now(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* xorshift128+ */
static uint64_t rs0 = 0x9E3779B97F4A7C15ULL, rs1 = 0xD1B54A32D192ED03ULL;
static uint64_t rnd(void) {
    uint64_t x = rs0, y = rs1; rs0 = y; x ^= x << 23;
    rs1 = x ^ y ^ (x >> 17) ^ (y >> 26); return rs1 + y;
}
static double urand(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }
static int irand(int k) { return (int)(urand() * k); }

static long energy_direct(const int *s, int *C) {
    long E = 0;
    for (int k = 1; k < n; k++) {
        int ck = 0;
        for (int i = 0; i + k < n; i++) ck += s[i] * s[i + k];
        if (C) C[k] = ck;
        E += (long)ck * ck;
    }
    return E;
}

/* Delta E for a move: flip spin i, and spin j if j >= 0 (j != i). Fills d if given. */
static long move_delta(const int *s, const int *C, int i, int j, int *d) {
    long dE = 0;
    int si = s[i];
    if (j < 0) {
        for (int k = 1; k < n; k++) {
            int v = 0;
            if (i + k < n) v += s[i + k];
            if (i - k >= 0) v += s[i - k];
            int dk = -2 * si * v;
            if (d) d[k] = dk;
            dE += (long)dk * (2 * C[k] + dk);
        }
    } else {
        int sj = s[j], D = j > i ? j - i : i - j;
        /* skew pairs: odd C_k stay 0 (theorem), so only even k change */
        for (int k = 2; k < n; k += 2) {
            int vi = 0, vj = 0;
            if (i + k < n) vi += s[i + k];
            if (i - k >= 0) vi += s[i - k];
            if (j + k < n) vj += s[j + k];
            if (j - k >= 0) vj += s[j - k];
            int dk = -2 * si * vi - 2 * sj * vj;
            if (k == D) dk += 4 * si * sj;
            if (d) d[k] = dk;
            dE += (long)dk * (2 * C[k] + dk);
        }
    }
    return dE;
}

static int nvars(void) { return skew_mode ? c_mid + 1 : n; }
static int mirror(int v) { return (skew_mode && v != c_mid) ? 2 * c_mid - v : -1; }

static void apply_move(int *s, int *C, long *E, int v, int *d) {
    int j = mirror(v);
    long dE = move_delta(s, C, v, j, d);
    if (j >= 0) { for (int k = 2; k < n; k += 2) C[k] += d[k]; }
    else for (int k = 1; k < n; k++) C[k] += d[k];
    s[v] = -s[v];
    if (j >= 0) s[j] = -s[j];
    *E += dE;
}

static void symmetrize(int *s) {
    for (int j = 1; j <= c_mid; j++) s[c_mid + j] = (j & 1) ? -s[c_mid - j] : s[c_mid - j];
}

/* Tabu search from s (in place). Returns best energy; s holds the best sequence found. */
static long tabu_search(int *s, int iters, int maxten) {
    static int *C, *best, *d, *tabu;
    if (!C) { C = malloc(n * sizeof(int)); best = malloc(n * sizeof(int));
              d = malloc(n * sizeof(int)); tabu = calloc(n, sizeof(int)); }
    int m = nvars();
    long E = energy_direct(s, C), bestE = E;
    memcpy(best, s, n * sizeof(int));
    for (int v = 0; v < m; v++) tabu[v] = 0;
    for (int it = 1; it <= iters; it++) {
        long bd = 0; int bv = -1;
        for (int v = 0; v < m; v++) {
            long dE = move_delta(s, C, v, mirror(v), NULL);
            if ((tabu[v] < it || E + dE < bestE) && (bv < 0 || dE < bd ||
                (dE == bd && (rnd() & 1)))) { bd = dE; bv = v; }
        }
        if (bv < 0) bv = irand(m);
        apply_move(s, C, &E, bv, d);
        tabu[bv] = it + 1 + (maxten > 0 ? irand(maxten + 1) : 0);
        if (E < bestE) { bestE = E; memcpy(best, s, n * sizeof(int)); }
    }
    memcpy(s, best, n * sizeof(int));
    return bestE;
}

/* Self-avoiding walk (written by us from the general idea in the literature's method prose):
 * from a start sequence, repeatedly move to the best neighbour that has not been visited in
 * this walk (visited set = hash table of 64-bit Zobrist hashes), for W steps.
 * Returns best energy; s holds the best sequence of the walk. */
#define HBITS 22
static uint64_t *htab; static uint32_t *hstamp; static uint32_t hgen;
static uint64_t *zob;
static int h_contains_insert(uint64_t h, int insert) {
    uint32_t idx = (uint32_t)(h >> (64 - HBITS));
    for (;;) {
        if (hstamp[idx] != hgen) { if (insert) { hstamp[idx] = hgen; htab[idx] = h; } return 0; }
        if (htab[idx] == h) return 1;
        idx = (idx + 1) & ((1u << HBITS) - 1);
    }
}
static long saw_walk(int *s, long W) {
    static int *C, *best, *d;
    int m = nvars();
    if (!C) { C = malloc(n * sizeof(int)); best = malloc(n * sizeof(int)); d = malloc(n * sizeof(int));
              htab = malloc(sizeof(uint64_t) << HBITS); hstamp = calloc(1u << HBITS, sizeof(uint32_t));
              zob = malloc(n * sizeof(uint64_t)); for (int i = 0; i < n; i++) zob[i] = rnd(); }
    if (W > (1L << (HBITS - 1))) W = 1L << (HBITS - 1);   /* keep table at most half full */
    hgen++;
    long E = energy_direct(s, C), bestE = E;
    memcpy(best, s, n * sizeof(int));
    uint64_t h = 0;
    for (int v = 0; v < m; v++) if (s[v] > 0) h ^= zob[v];
    h_contains_insert(h, 1);
    for (long st = 0; st < W; st++) {
        long bd = 0; int bv = -1;
        for (int v = fixed_b; v < m; v++) {
            if (h_contains_insert(h ^ zob[v], 0)) continue;
            long dE = move_delta(s, C, v, mirror(v), NULL);
            if (bv < 0 || dE < bd || (dE == bd && (rnd() & 1))) { bd = dE; bv = v; }
        }
        if (bv < 0) break;
        apply_move(s, C, &E, bv, d);
        h ^= zob[bv]; h_contains_insert(h, 1);
        if (E < bestE) { bestE = E; memcpy(best, s, n * sizeof(int)); }
    }
    memcpy(s, best, n * sizeof(int));
    return bestE;
}

static void write_bits(FILE *f, const int *s) {
    for (int i = 0; i < n; i++) fputc(s[i] > 0 ? '1' : '0', f);
}

static int verify(int seed) {
    int *s = malloc(n * sizeof(int)), *C = malloc(n * sizeof(int)),
        *C2 = malloc(n * sizeof(int)), *d = malloc(n * sizeof(int));
    rs0 ^= (uint64_t)seed * 0x9E3779B97F4A7C15ULL; for (int i = 0; i < 20; i++) rnd();
    int bad = 0;
    for (int mode = 0; mode < 2; mode++) {
        skew_mode = mode;
        for (int i = 0; i < n; i++) s[i] = (rnd() & 1) ? 1 : -1;
        if (skew_mode) symmetrize(s);
        long E = energy_direct(s, C);
        for (int step = 0; step < 2000; step++) {
            int v = irand(nvars());
            apply_move(s, C, &E, v, d);
            long Ed = energy_direct(s, C2);
            if (Ed != E || memcmp(C + 1, C2 + 1, (n - 1) * sizeof(int))) { bad++; break; }
            if (skew_mode) for (int k = 1; k < n; k += 2) if (C[k]) { bad++; step = 1 << 30; break; }
        }
        printf("verify mode=%s n=%d: %s (final E=%ld)\n", mode ? "skew" : "free", n,
               bad ? "MISMATCH" : "ok", E);
    }
    return bad ? 1 : 0;
}

/* Bandit over partitions ("maps from our own runs"): arm a fixes the first b variables of the
 * skew-symmetric sequence (s_0 = +1 always, by the sign symmetry E(-s) = E(s)), so there are
 * 2^(b-1) arms. Each pull runs one self-avoiding walk from a random start inside the arm.
 * Arm choice: Gaussian Thompson sampling on the walks' best energies with a pooled variance. */
static double gauss(void) {
    double u = urand(), v = urand();
    if (u < 1e-300) u = 1e-300;
    return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}
#define TOPK 32
static int run_bandit(int b, long walklen, double tlimit, const char *out) {
    int A = 1 << (b - 1);
    long *cnt = calloc(A, sizeof(long)); double *sum = calloc(A, sizeof(double)), *sq = calloc(A, sizeof(double));
    int *s = malloc(n * sizeof(int)), *gbest = malloc(n * sizeof(int));
    int **top = malloc(TOPK * sizeof(int *)); long topE[TOPK]; int ntop = 0;
    for (int k = 0; k < TOPK; k++) top[k] = malloc(n * sizeof(int));
    long gbestE = -1, pulls = 0; char fn[512]; double lastsave = 0;
    fixed_b = b;
    while (now() - t0 < tlimit) {
        int arm = -1;
        if (pulls < A) arm = (int)pulls;
        else {
            double within = 0; long dof = 0;
            for (int a = 0; a < A; a++) if (cnt[a] > 0) {
                within += sq[a] - sum[a] * sum[a] / cnt[a]; dof += cnt[a] - 1; }
            double var = dof > 0 ? within / dof : 1e6;
            double bestth = 0;
            for (int a = 0; a < A; a++) {
                double th = sum[a] / cnt[a] + sqrt(var / cnt[a]) * gauss();
                if (arm < 0 || th < bestth) { bestth = th; arm = a; }
            }
        }
        /* prefix: s_0 = +1, s_1..s_{b-1} from the arm's bits */
        s[0] = 1;
        for (int v = 1; v < b; v++) s[v] = ((arm >> (v - 1)) & 1) ? 1 : -1;
        for (int v = b; v <= c_mid; v++) s[v] = (rnd() & 1) ? 1 : -1;
        symmetrize(s);
        long E = saw_walk(s, walklen);
        pulls++; cnt[arm]++; sum[arm] += E; sq[arm] += (double)E * E;
        /* keep the TOPK best distinct results */
        int dup = 0;
        for (int k = 0; k < ntop && !dup; k++) if (topE[k] == E && !memcmp(top[k], s, n * sizeof(int))) dup = 1;
        if (!dup) {
            if (ntop < TOPK) { memcpy(top[ntop], s, n * sizeof(int)); topE[ntop++] = E; }
            else { int w = 0; for (int k = 1; k < TOPK; k++) if (topE[k] > topE[w]) w = k;
                   if (E < topE[w]) { memcpy(top[w], s, n * sizeof(int)); topE[w] = E; } }
        }
        double t = now() - t0;
        if (gbestE < 0 || E < gbestE) {
            gbestE = E; memcpy(gbest, s, n * sizeof(int));
            printf("t=%.1f pull=%ld arm=%d E=%ld F=%.4f\n", t, pulls, arm, E, (double)n * n / (2.0 * E));
            fflush(stdout);
            snprintf(fn, sizeof fn, "%s.best", out);
            FILE *f = fopen(fn, "w"); write_bits(f, gbest); fprintf(f, "\n%ld\n", gbestE); fclose(f);
        }
        if (t - lastsave > 60 || now() - t0 >= tlimit) {
            lastsave = t;
            snprintf(fn, sizeof fn, "%s.top", out);
            FILE *f = fopen(fn, "w");
            for (int k = 0; k < ntop; k++) { write_bits(f, top[k]); fprintf(f, "\n"); }
            fclose(f);
            snprintf(fn, sizeof fn, "%s.arms", out);
            f = fopen(fn, "w");
            for (int a = 0; a < A; a++) fprintf(f, "%d %ld %.1f\n", a, cnt[a], cnt[a] ? sum[a] / cnt[a] : 0.0);
            fclose(f);
            long mn = -1, mx = 0; for (int a = 0; a < A; a++) { if (mn < 0 || cnt[a] < mn) mn = cnt[a]; if (cnt[a] > mx) mx = cnt[a]; }
            printf("status t=%.0f pulls=%ld best=%ld pulls/arm min=%ld max=%ld\n", t, pulls, gbestE, mn, mx);
            fflush(stdout);
        }
    }
    printf("done t=%.1f pulls=%ld best E=%ld F=%.4f\n", now() - t0, pulls, gbestE, (double)n * n / (2.0 * gbestE));
    return 0;
}

int main(int argc, char **argv) {
    const char *mode = "skew2free", *out = "run", *init = NULL;
    double tlimit = 60, tswitch = -1;
    int seed = 1, P = 40, verify_only = 0;
    double iterfac = 8.0, tenfac = 0.15;
    int use_saw = 0, bandit_b = 0; long walklen = 100000;
    n = 527;
    for (int a = 1; a < argc; a++) {
        if (!strcmp(argv[a], "-n")) n = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-mode")) mode = argv[++a];
        else if (!strcmp(argv[a], "-time")) tlimit = atof(argv[++a]);
        else if (!strcmp(argv[a], "-switch")) tswitch = atof(argv[++a]);
        else if (!strcmp(argv[a], "-seed")) seed = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-out")) out = argv[++a];
        else if (!strcmp(argv[a], "-init")) init = argv[++a];
        else if (!strcmp(argv[a], "-pop")) P = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-iterfac")) iterfac = atof(argv[++a]);
        else if (!strcmp(argv[a], "-tenfac")) tenfac = atof(argv[++a]);
        else if (!strcmp(argv[a], "-verify")) verify_only = 1;
        else if (!strcmp(argv[a], "-saw")) use_saw = 1;
        else if (!strcmp(argv[a], "-bandit")) bandit_b = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-walk")) walklen = atol(argv[++a]);
        else { fprintf(stderr, "unknown arg %s\n", argv[a]); return 2; }
    }
    c_mid = (n - 1) / 2;
    if (verify_only) return verify(seed);
    int want_skew = !strcmp(mode, "skew") || !strcmp(mode, "skew2free");
    if (want_skew && n % 2 == 0) { fprintf(stderr, "skew needs odd n\n"); return 2; }
    if (!strcmp(mode, "skew2free") && tswitch < 0) tswitch = tlimit / 2;
    skew_mode = want_skew;
    rs0 ^= (uint64_t)seed * 0x9E3779B97F4A7C15ULL; rs1 ^= (uint64_t)seed * 0xBF58476D1CE4E5B9ULL;
    for (int i = 0; i < 20; i++) rnd();
    if (bandit_b > 0) {
        if (!skew_mode) { fprintf(stderr, "bandit needs -mode skew\n"); return 2; }
        t0 = now(); return run_bandit(bandit_b, walklen, tlimit, out);
    }

    int **pop = malloc(P * sizeof(int *)); long *popE = malloc(P * sizeof(long));
    int *child = malloc(n * sizeof(int)), *gbest = malloc(n * sizeof(int));
    long gbestE = -1;
    int loaded = 0;
    if (init) {
        FILE *f = fopen(init, "r"); char *line = malloc(n + 16);
        while (f && loaded < P && fgets(line, n + 16, f)) {
            if ((int)strcspn(line, "\r\n") != n) continue;
            pop[loaded] = malloc(n * sizeof(int));
            for (int i = 0; i < n; i++) pop[loaded][i] = line[i] == '1' ? 1 : -1;
            loaded++;
        }
        if (f) fclose(f);
        free(line);
    }
    t0 = now();
    int m = nvars();
    int iters = (int)(iterfac * m), maxten = (int)(tenfac * m);
    for (int p = 0; p < P; p++) {
        if (p >= loaded) {
            pop[p] = malloc(n * sizeof(int));
            for (int i = 0; i < n; i++) pop[p][i] = (rnd() & 1) ? 1 : -1;
        }
        if (skew_mode) symmetrize(pop[p]);
        popE[p] = use_saw ? saw_walk(pop[p], walklen) : tabu_search(pop[p], iters, maxten);
        if (gbestE < 0 || popE[p] < gbestE) { gbestE = popE[p]; memcpy(gbest, pop[p], n * sizeof(int)); }
    }
    printf("init t=%.1f mode=%s n=%d P=%d loaded=%d best E=%ld F=%.4f\n", now() - t0,
           skew_mode ? "skew" : "free", n, P, loaded, gbestE, (double)n * n / (2.0 * gbestE));
    fflush(stdout);

    long gen = 0; double lastlog = 0, lastsave = 0;
    char fn[512];
    while (now() - t0 < tlimit) {
        if (skew_mode && tswitch >= 0 && now() - t0 >= tswitch && !strcmp(mode, "skew2free")) {
            skew_mode = 0; m = nvars(); iters = (int)(iterfac * m); maxten = (int)(tenfac * m);
            printf("switch to free at t=%.1f gen=%ld best E=%ld\n", now() - t0, gen, gbestE);
        }
        int a = irand(P), b = irand(P), pa = popE[a] <= popE[b] ? a : b;
        a = irand(P); b = irand(P); int pb = popE[a] <= popE[b] ? a : b;
        int nv = nvars();
        if (urand() < 0.9) for (int v = 0; v < nv; v++) child[v] = (rnd() & 1) ? pop[pa][v] : pop[pb][v];
        else memcpy(child, pop[pa], nv * sizeof(int));
        for (int v = 0; v < nv; v++) if (urand() < 1.0 / nv) child[v] = -child[v];
        if (skew_mode) symmetrize(child);
        long cE = use_saw ? saw_walk(child, walklen) : tabu_search(child, iters, maxten);
        gen++;
        int worst = 0; for (int p = 1; p < P; p++) if (popE[p] > popE[worst]) worst = p;
        int dup = 0;
        for (int p = 0; p < P && !dup; p++) if (popE[p] == cE && !memcmp(pop[p], child, n * sizeof(int))) dup = 1;
        if (!dup && cE < popE[worst]) { memcpy(pop[worst], child, n * sizeof(int)); popE[worst] = cE; }
        double t = now() - t0;
        if (cE < gbestE) {
            gbestE = cE; memcpy(gbest, child, n * sizeof(int));
            printf("t=%.1f gen=%ld E=%ld F=%.4f %s\n", t, gen, gbestE, (double)n * n / (2.0 * gbestE),
                   skew_mode ? "skew" : "free");
            fflush(stdout);
            snprintf(fn, sizeof fn, "%s.best", out);
            FILE *f = fopen(fn, "w"); write_bits(f, gbest); fprintf(f, "\n%ld\n", gbestE); fclose(f);
        }
        if (t - lastlog > 60) { lastlog = t;
            long sum = 0; for (int p = 0; p < P; p++) sum += popE[p];
            printf("status t=%.0f gen=%ld best=%ld popmean=%.0f\n", t, gen, gbestE, (double)sum / P);
            fflush(stdout); }
        if (t - lastsave > 30) { lastsave = t;
            snprintf(fn, sizeof fn, "%s.pop", out);
            FILE *f = fopen(fn, "w");
            for (int p = 0; p < P; p++) { write_bits(f, pop[p]); fputc('\n', f); }
            fclose(f); }
    }
    snprintf(fn, sizeof fn, "%s.pop", out);
    FILE *f = fopen(fn, "w");
    for (int p = 0; p < P; p++) { write_bits(f, pop[p]); fputc('\n', f); }
    fclose(f);
    snprintf(fn, sizeof fn, "%s.best", out);
    f = fopen(fn, "w"); write_bits(f, gbest); fprintf(f, "\n%ld\n", gbestE); fclose(f);
    printf("done t=%.1f gen=%ld best E=%ld F=%.4f\n", now() - t0, gen, gbestE, (double)n * n / (2.0 * gbestE));
    return 0;
}
