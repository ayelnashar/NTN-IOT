/* Chronological LR-FHSS cell simulator (ntnsim v2.0).
 *
 * Same cell, timeline and message stream as cellsim.c. Every transmission is
 * placed on the air at its actual time with its own persistent hopping
 * sequence (one of n_grids grids, a channel per header replica and fragment,
 * no immediate repeat) and its own received power and block fading. At the
 * end of a transmission the gateway decodes it against every co-channel
 * element that overlaps it in time (time-weighted interference power, SIR
 * capture threshold, SNR threshold), with half-duplex blanking by its own
 * acknowledgement transmissions when configured. The packet needs one header
 * replica and `need` fragments.
 *
 * Confirmed mode: one acknowledgement transmitter per cell with a reservation
 * calendar. RX1 (RECEIVE_DELAY1) is tried, then RX2 (RECEIVE_DELAY2); a
 * window is usable only if the transmitter is idle for the whole
 * acknowledgement. Every received copy is acknowledged. Without an
 * acknowledgement the device retransmits RETRANSMIT_TIMEOUT = U(1,3) s after
 * its RX2 window, up to NbTrans transmissions, if the transmission still fits
 * in the contact and the deadline (LoRaWAN TS001-1.0.4).
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define RING 8
#define MAXE 40

typedef struct {
    int n_steps; double dt;
    const double *lam1, *rtt, *cend, *wgt; const int *ebin, *dop_ok;
    const int *wait_off; const double *wait_val;
    int n_bins; const int *bin_off;
    const double *r_p, *r_k, *r_snr1, *r_snr2; const double *n0_bin;
    /* frame */
    int nh, nf, need, n_grids, grid; double th, tf, t_last, snr_req, obw_db, capture_db;
    /* procedure */
    double t0, t1, win_lo, win_hi, deadline, coh, gd_ul;
    int confirmed, nbtrans, half_duplex;
    int used[2]; double delay[2], t_ack[2], ack_req[2], w_det[2];
    double off_t, rto_lo, rto_hi;
    /* energy (mA, s) */
    double i_tx, i_rx, e_fix;
    double scale; uint64_t seed;
    /* broad footprints: background devices spread over the footprint, probes at the site */
    int fp; const double *fp_cdf; double probe_q;
} Cfg;

typedef struct {
    double W, W_ok, W_del, W_conf, W_conf_ok, W_e, W_lat, W_tx;
    double W_cause[8];
    double n_arr, n_counted, n_tx, n_rx, n_ack, n_ack_rx1, n_noack, n_blank_el, n_el, ack_busy, unfinished;
    double rate_hist[64];          /* transmissions starting per second, histogram of 2 s windows (counts) */
} Out;

enum { C_OK, C_SNR, C_DOP, C_COLL, C_NOCOV, C_BLOCK, C_EXP, C_DL };

typedef struct { uint64_t s; int has; double spare; } Rng;
static inline uint64_t sm64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline double ur(Rng *r) { return (sm64(&r->s) >> 11) * (1.0 / 9007199254740992.0); }
static inline int ri(Rng *r, int n) { int k = (int)(ur(r) * n); return k < n ? k : n - 1; }
static double nrm(Rng *r) {
    if (r->has) { r->has = 0; return r->spare; }
    double u1 = ur(r); while (u1 <= 1e-300) u1 = ur(r);
    double u2 = ur(r), q = sqrt(-2 * log(u1));
    r->spare = q * sin(2 * M_PI * u2); r->has = 1; return q * cos(2 * M_PI * u2);
}
static double rician(Rng *r, double kdb) {
    double k = pow(10, kdb / 10), s = sqrt(k / (k + 1)), sg = sqrt(1 / (2 * (k + 1)));
    double x = s + sg * nrm(r), y = sg * nrm(r); return x * x + y * y;
}
static long poisson(Rng *r, double m) {
    if (m <= 0) return 0;
    if (m < 30) { double L = exp(-m), p = ur(r); long k = 0; while (p > L) { k++; p *= ur(r); } return k; }
    long k = lround(m + sqrt(m) * nrm(r)); return k < 0 ? 0 : k;
}
typedef struct { long idx[RING]; float val[RING]; int pos; } Fade;
static void fade_init(Fade *f) { for (int i = 0; i < RING; i++) f->idx[i] = -1; f->pos = 0; }
static double fade_blk(Fade *f, Rng *r, long b, double kdb) {
    for (int i = 0; i < RING; i++) if (f->idx[i] == b) return f->val[i];
    double v = rician(r, kdb); f->idx[f->pos] = b; f->val[f->pos] = (float)v; f->pos = (f->pos + 1) % RING; return v;
}
static double fade_avg(Fade *f, Rng *r, double t0, double t1, double coh, double kdb) {
    long b0 = (long)floor(t0 / coh), b1 = (long)floor(t1 / coh);
    if (t1 <= t0) return fade_blk(f, r, b0, kdb);
    if ((b1 + 1) * coh - t1 >= coh - 1e-12) b1--;
    if (b1 < b0) b1 = b0;
    double a = 0, d = t1 - t0;
    for (long b = b0; b <= b1; b++) { double ov = fmin(t1, (b + 1) * coh) - fmax(t0, b * coh); if (ov > 0) a += fade_blk(f, r, b, kdb) * ov; }
    return a / d;
}

typedef struct {
    int rec, step, counted, alive, n_tx, got_ul, bin;
    double gt, lim, w, e, t_start, lat_ul, ph;
    long txid; int ch[MAXE]; float pw[MAXE]; float fd[MAXE];
    Rng rng; Fade ful, fdl;
} Msg;
static Msg *M; static int n_m, cap_m, *freel, n_free;
static int new_msg(void) {
    if (n_free) return freel[--n_free];
    if (n_m == cap_m) { cap_m = cap_m ? 2 * cap_m : 65536; M = realloc(M, cap_m * sizeof(Msg)); freel = realloc(freel, cap_m * sizeof(int)); }
    return n_m++;
}

enum { E_STEP, E_TX, E_END };
typedef struct { double t; uint64_t seq; int type, id; long aux; } Ev;
static Ev *H; static int n_h, cap_h; static uint64_t seqc;
static void push(double t, int type, int id, long aux) {
    if (n_h == cap_h) { cap_h = cap_h ? 2 * cap_h : 1 << 16; H = realloc(H, cap_h * sizeof(Ev)); }
    Ev e = { t, seqc++, type, id, aux }; int i = n_h++;
    while (i > 0) { int p = (i - 1) / 2; if (H[p].t < e.t || (H[p].t == e.t && H[p].seq < e.seq)) break; H[i] = H[p]; i = p; }
    H[i] = e;
}
static Ev pop(void) {
    Ev top = H[0], x = H[--n_h]; int i = 0;
    for (;;) { int c = 2 * i + 1; if (c >= n_h) break;
        if (c + 1 < n_h && (H[c + 1].t < H[c].t || (H[c + 1].t == H[c].t && H[c + 1].seq < H[c].seq))) c++;
        if (x.t < H[c].t || (x.t == H[c].t && x.seq < H[c].seq)) break; H[i] = H[c]; i = c; }
    if (n_h) H[i] = x; return top;
}

/* co-channel element lists */
typedef struct { double s, e; float pw; long tx; } El;
typedef struct { El *v; int n, cap; } Chan;
static Chan *CH; static int n_ch;
static void ch_add(int c, double s, double e, float pw, long tx, double now) {
    Chan *q = &CH[c];
    if (q->n == q->cap) {                                  /* compact: drop elements that ended long ago */
        int k = 0; for (int i = 0; i < q->n; i++) if (q->v[i].e > now - 10.0) q->v[k++] = q->v[i];
        q->n = k;
        if (q->n == q->cap) { q->cap = q->cap ? 2 * q->cap : 32; q->v = realloc(q->v, q->cap * sizeof(El)); }
    }
    q->v[q->n++] = (El){ s, e, pw, tx };
}
/* acknowledgement calendar (device time frame) */
static double *AK; static int n_ak, cap_ak;
static int ak_free(double a, double b) { for (int i = 0; i < n_ak; i++) if (AK[2 * i] < b && AK[2 * i + 1] > a) return 0; return 1; }
static void ak_add(double a, double b, double now) {
    if (n_ak == cap_ak) {
        int k = 0; for (int i = 0; i < n_ak; i++) if (AK[2 * i + 1] > now - 10.0) { AK[2 * k] = AK[2 * i]; AK[2 * k + 1] = AK[2 * i + 1]; k++; }
        n_ak = k;
        if (n_ak == cap_ak) { cap_ak = cap_ak ? 2 * cap_ak : 256; AK = realloc(AK, 2 * cap_ak * sizeof(double)); }
    }
    AK[2 * n_ak] = a; AK[2 * n_ak + 1] = b; n_ak++;
}

static const Cfg *C; static Out *O; static Rng G; static long txc; static uint64_t serial;
static double el_s[MAXE], el_e[MAXE]; static int n_el;
static double win_cnt_t0; static double win_cnt;

static inline int stepof(double t) { int j = (int)floor(t / C->dt); return j < 0 ? 0 : (j >= C->n_steps ? C->n_steps - 1 : j); }
static int lim_cause(Msg *m) { return (C->cend[m->step] <= m->gt + C->deadline) ? C_NOCOV : C_EXP; }

static void finish(int id, int cause) {
    Msg *m = &M[id]; if (!m->alive) return; m->alive = 0;
    if (m->counted) {
        double w = m->w;
        O->W += w; O->W_cause[cause] += w; O->W_e += w * m->e; O->W_tx += w * m->n_tx;
        if (m->got_ul) { O->W_del += w; O->W_lat += w * m->lat_ul; if (m->lat_ul <= C->deadline + 1e-9) O->W_ok += w; }
        if (cause == C_OK && C->confirmed) O->W_conf += w;     /* acknowledged in time (checked by caller) */
    }
    freel[n_free++] = id;
}

static void tx_start(int id, double t) {
    Msg *m = &M[id];
    m->t_start = t; m->n_tx++; m->txid = ++txc; O->n_tx += 1;
    m->e += C->i_tx * (n_el ? el_e[n_el - 1] : 0) + C->i_rx * (C->w_det[0] * C->used[0] + C->w_det[1]);
    if (t - win_cnt_t0 >= 2.0) {                           /* offered-rate histogram over 2 s windows */
        if (win_cnt_t0 >= C->win_lo && win_cnt_t0 < C->win_hi) { int b = (int)(win_cnt / 2.0 / 4.0); if (b > 63) b = 63; O->rate_hist[b] += 1; }
        win_cnt_t0 += 2.0 * floor((t - win_cnt_t0) / 2.0); win_cnt = 0;
    }
    win_cnt += 1;
    int gidx = ri(&m->rng, C->n_grids), prev = -1;
    double p_mw = pow(10, C->r_p[m->rec] / 10);
    for (int k = 0; k < n_el; k++) {
        int c = ri(&m->rng, C->grid);
        if (c == prev) c = (c + 1 + ri(&m->rng, C->grid - 1)) % C->grid;
        prev = c;
        double fd = fade_avg(&m->ful, &m->rng, m->ph + t + el_s[k], m->ph + t + el_e[k], C->coh, C->r_k[m->rec]);
        m->ch[k] = gidx * C->grid + c; m->fd[k] = (float)fd; m->pw[k] = (float)(p_mw * fd);
        ch_add(m->ch[k], t + el_s[k], t + el_e[k], m->pw[k], m->txid, t);
    }
    push(t + el_e[n_el - 1], E_END, id, m->txid);
}

static void tx_end(int id, double t) {
    Msg *m = &M[id];
    double rtt = C->rtt[stepof(t)];
    int ok = 0, n_snr = 0, n_col = 0;
    if (C->dop_ok[stepof(m->t_start)]) {
        double snr0 = C->r_p[m->rec] - C->n0_bin[m->bin] - C->obw_db;
        int hdr = 0, frag = 0;
        for (int k = 0; k < n_el; k++) {
            double a = m->t_start + el_s[k], b = m->t_start + el_e[k], dur = b - a;
            O->n_el += 1;
            if (snr0 + 10 * log10(fmax(m->fd[k], 1e-12)) < C->snr_req) { n_snr++; continue; }
            if (C->half_duplex && !ak_free(a - rtt, b - rtt)) { O->n_blank_el += 1; n_col++; continue; }
            Chan *q = &CH[m->ch[k]]; double si = 0; int keep = 0;
            for (int i = 0; i < q->n; i++) {             /* scan and drop elements that can no longer overlap */
                El *x = &q->v[i];
                if (x->e < t - 3.0) continue;             /* every packet lasts less than 3 s */
                q->v[keep++] = *x;
                if (x->tx == m->txid || x->e <= a || x->s >= b) continue;
                si += x->pw * (fmin(b, x->e) - fmax(a, x->s)) / dur;
            }
            q->n = keep;
            if (si > 0 && 10 * log10(m->pw[k] / si) < C->capture_db) { n_col++; continue; }
            if (k < C->nh) hdr++; else frag++;
        }
        ok = hdr >= 1 && frag >= C->need;
    }
    if (ok) {
        O->n_rx += 1;
        if (!m->got_ul) { m->got_ul = 1; m->lat_ul = t + (C->gd_ul >= 0 ? C->gd_ul : rtt / 2) - m->gt; }
        if (!C->confirmed) { finish(id, m->lat_ul <= C->deadline + 1e-9 ? C_OK : C_EXP); return; }
        int w = -1;
        for (int q = 0; q < 2; q++) {
            if (!C->used[q]) continue;
            double a = t + C->delay[q];
            if (ak_free(a, a + C->t_ack[q])) { w = q; ak_add(a, a + C->t_ack[q], t); O->ack_busy += C->t_ack[q]; break; }
        }
        if (w >= 0) {
            O->n_ack += 1; if (w == 0) O->n_ack_rx1 += 1;
            double a = t + C->delay[w], b = a + C->t_ack[w];
            m->e += C->i_rx * (C->t_ack[w] - C->w_det[w] - (w == 0 ? C->w_det[1] : 0));
            double snr = (w == 0 ? C->r_snr1 : C->r_snr2)[m->rec];
            double fd = fade_avg(&m->fdl, &m->rng, a, b, C->coh, C->r_k[m->rec]);
            if (snr + 10 * log10(fmax(fd, 1e-12)) >= C->ack_req[w] && b <= C->cend[m->step]) {
                if (b - m->gt <= C->deadline + 1e-9) { finish(id, C_OK); return; }
                finish(id, C_EXP); return;
            }
        } else O->n_noack += 1;
    } else if (!C->confirmed) { finish(id, !C->dop_ok[stepof(m->t_start)] ? C_DOP : (n_snr >= n_col ? C_SNR : C_COLL)); return; }
    /* confirmed, no acknowledgement received: retransmit if allowed */
    if (m->n_tx >= C->nbtrans) { finish(id, m->got_ul ? C_DL : (!C->dop_ok[stepof(m->t_start)] ? C_DOP : (n_snr >= n_col ? C_SNR : C_COLL))); return; }
    double tn = t + C->delay[1] + C->w_det[1] + C->rto_lo + (C->rto_hi - C->rto_lo) * ur(&m->rng);
    if (tn < m->t_start + C->off_t) tn = m->t_start + C->off_t;
    if (tn + el_e[n_el - 1] > m->lim) { finish(id, m->got_ul ? C_DL : lim_cause(m)); return; }
    push(tn, E_TX, id, 0);
}

static void do_step(int j, double t) {
    if (j + 1 < C->n_steps && (j + 1) * C->dt < C->t1) push((j + 1) * C->dt, E_STEP, j + 1, 0);
    double lam = C->lam1[j] * C->scale;
    if (lam <= 0) return;
    long n = poisson(&G, lam * C->dt);
    int nw = C->wait_off[j + 1] - C->wait_off[j];
    int b0 = C->ebin[j];
    double toa = el_e[n_el - 1];
    for (long i = 0; i < n; i++) {
        int id = new_msg(); Msg *m = &M[id];
        memset(m, 0, sizeof(Msg));
        uint64_t sd = C->seed * 0x9E3779B97F4A7C15ULL ^ (++serial * 0xD1B54A32D192ED03ULL);
        m->rng.s = sm64(&sd); fade_init(&m->ful); fade_init(&m->fdl);
        double span = fmin(C->dt, C->cend[j] - toa - t); if (span <= 0) span = C->dt;
        double ts = t + ur(&G) * span;
        double wait = nw > 0 ? C->wait_val[C->wait_off[j] + ri(&m->rng, nw)] : 0.0;
        m->gt = ts - wait; m->step = j; m->alive = 1; m->w = C->wgt[j];
        int b = b0, probe = 1;
        if (C->fp && ur(&G) >= C->probe_q) {          /* background device somewhere in the footprint */
            double u = ur(&G); probe = 0; b = 0;
            while (b < C->n_bins - 1 && C->fp_cdf[b] < u) b++;
        }
        int nb = C->bin_off[b + 1] - C->bin_off[b];
        m->bin = b;
        m->counted = probe && m->gt >= C->win_lo && m->gt < C->win_hi;
        m->rec = C->bin_off[b] + ri(&m->rng, nb);
        m->lim = fmin(C->cend[j], m->gt + C->deadline); m->e = C->e_fix;
        m->ph = ur(&m->rng) * C->coh;
        O->n_arr += 1; if (m->counted) O->n_counted += 1;
        if (ts + toa > m->lim) { finish(id, lim_cause(m)); continue; }
        push(ts, E_TX, id, 0);
    }
}

int lorasim_run(const Cfg *cfg, Out *out) {
    C = cfg; O = out;
    n_m = n_free = 0; n_h = 0; seqc = 0; txc = 0; serial = 0; n_ak = 0;
    G.s = cfg->seed * 0xA24BAED4963EE407ULL + 777; G.has = 0;
    n_el = 0; double t = 0;
    for (int k = 0; k < cfg->nh; k++) { el_s[n_el] = t; el_e[n_el] = t + cfg->th; t += cfg->th; n_el++; }
    for (int k = 0; k < cfg->nf; k++) { double d = k < cfg->nf - 1 ? cfg->tf : cfg->t_last; el_s[n_el] = t; el_e[n_el] = t + d; t += d; n_el++; }
    n_ch = cfg->n_grids * cfg->grid; CH = calloc(n_ch, sizeof(Chan));
    win_cnt_t0 = cfg->t0; win_cnt = 0;
    int j0 = (int)floor(cfg->t0 / cfg->dt); if (j0 < 0) j0 = 0;
    push(j0 * cfg->dt, E_STEP, j0, 0);
    while (n_h) {
        Ev e = pop();
        if (e.t > cfg->t1) break;
        switch (e.type) {
        case E_STEP: do_step(e.id, e.t); break;
        case E_TX: if (M[e.id].alive) tx_start(e.id, e.t); break;
        case E_END: if (M[e.id].alive && M[e.id].txid == e.aux) tx_end(e.id, e.t); break;
        }
    }
    double unf = 0;
    for (int i = 0; i < n_m; i++) if (M[i].alive) { if (M[i].counted) unf += 1; finish(i, C_NOCOV); }
    out->unfinished = unf;
    for (int c = 0; c < n_ch; c++) free(CH[c].v);
    free(CH); free(M); free(freel); free(H); free(AK);
    M = NULL; freel = NULL; H = NULL; AK = NULL; cap_m = cap_h = cap_ak = 0;
    return 0;
}
