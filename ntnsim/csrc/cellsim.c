/* Chronological NB-IoT / LTE-M cell simulator (ntnsim v2.2).
 *
 * One satellite cell (the beam that serves the reference site) is simulated
 * event by event over the arrival window of the study. Message starts follow
 * the release profile of the executed device schedules (piecewise constant per
 * timeline step); every message is one device transaction:
 *
 *   sync + GNSS -> access-barring check (deferral when barred) -> NPRACH
 *   occasion of its coverage level -> preamble (contention with every device
 *   that picked the same preamble) -> response job at the base station ->
 *   FIFO downlink server shared by responses, uplink grants and final messages
 *   -> response must reach the device inside its window (late responses are
 *   not sent) -> contention resolved by Msg3: one decoder succeeds, two or more
 *   collide and wait for the contention-resolution timer -> data transport
 *   blocks on an uplink subcarrier pool (EDT: first block on the response
 *   grant; every later attempt needs a downlink grant) with HARQ chase
 *   combining on a block-fading channel -> final downlink message.
 *
 * v2.2 (review of v19): the contention-resolution timer governs the final message and Msg3 retransmission
 * grants (TS 36.321 5.1.5, started at the end of each Msg3 transmission plus the UE-eNB round trip in NTN); a
 * final message that cannot reach the device before the timer expires is not sent, and the device restarts the
 * random access with its data (the network keeps the first copy). The response window opens 4 subframes (41 for
 * 64 or more repetitions; 3 for LTE-M) after the last preamble subframe plus the round trip (TS 36.321 5.1.4);
 * the 40 ms NPRACH gap every 64 repetitions is part of the preamble (TS 36.211 10.1.6.1); downlink jobs start at
 * the NPDCCH search-space occasions of their level; windows and timers are capped at 10.24 s (TS 36.331). Msg3
 * uses one grant per coverage level, set before the identities are known (EDT, configured maximum TBS), starting
 * k0 after the response. The barring controller can use only receiver-observable inputs (bar_obs = 1): detected
 * preambles, Msg3 outcomes, late responses and the busy time that has elapsed. A device applies a backoff only
 * after it has decoded a response carrying the backoff indicator.
 *
 * Every queue is served in the order jobs reach it, because jobs enter a
 * server only when their arrival event is processed and events are processed
 * in time order. Access-class barring is a closed-loop controller that
 * updates per-level barred fractions in 10 % steps from measured downlink
 * utilisation, late responses and uplink backlog; barred devices defer and
 * re-check. Delivery is counted per generated message, weighted so that the
 * estimand equals the stationary engine's (a device at the reference site).
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define NL 3
#define NRAR 13
#define NESC 8
#define RING 8

/* ------------------------------------------------------------------ inputs */
typedef struct {
    /* timeline */
    int n_steps; double dt;
    const double *lam1;      /* msgs/s at load scale 1, per step */
    const double *rtt;       /* UE-base station round trip per step (s) */
    const double *fdr;       /* Doppler rate per step (Hz/s) */
    const double *cend;      /* contact end time per step (s) */
    const double *wgt;       /* estimand weight per step (1 / devices in cell) */
    const int *ebin;         /* elevation bin per step */
    const int *wait_off;     /* per-step offsets into wait_val (n_steps+1) */
    const double *wait_val;  /* waits (s) of schedule records starting in the step */
    /* link record library */
    int n_bins; const int *bin_off;
    const int *r_acq, *r_l0, *r_det, *r_ulok, *r_ulwhy, *r_ntb, *r_units;
    const double *r_cn0, *r_k, *r_req, *r_ttb, *r_scs, *r_snrdl;
    const double *r_dci_sf, *r_dci_req, *r_fin_sf, *r_fin_req;   /* [rec*NESC + k] */
    int n_esc;
    /* procedure */
    double t0, t1, win_lo, win_hi, deadline, pre_s, gd;
    int L; int reps[NL]; double period[NL]; int npre[NL];
    double ra_win[NL], cr_timer[NL], ctrl_s[NL];
    int rar_nmax[NL]; double rar_sf[NL * NRAR], rar_req[NL * NRAR];
    double preamble_s, backoff_s; int rach_max, ce_attempts, harq_max;
    double harq_proc, coh, avail, gap;
    int ul_units; double ul_dil;
    double f_hz, resid_ppm, precomp_s, max_fo_frac;
    /* energy (mA, s) */
    double i_idle, i_rx, i_tx, q0, setup_extra, inact_s; int rai, edt;
    /* barring */
    int bar_mode;            /* 0 none, 1 closed-loop access-class barring */
    double bar_step, bar_T, bar_hi, bar_lo, late_hi, ul_hi, bar_retry_s, coll_hi, coll_lo;
    int bar_restrict;
    /* run */
    double scale; uint64_t seed;
    int trace;               /* per-step diagnostics */
    /* broad footprints: background devices spread over the footprint, probes at the site */
    int fp; const double *fp_cdf; double probe_q;
    const double *lam_probe;       /* v2.1, broad footprints: site release rate at each step (counted probes) */
    /* v2.2 */
    double ra_off[NL];       /* response-window offset after the last preamble subframe (s) */
    double pre_dur[NL];      /* preamble duration including NPRACH gaps (s) */
    double pd_T[NL];         /* NPDCCH search-space period of the level (s); 0: no alignment */
    double msg3_k0;          /* Msg3 scheduling delay after the end of the response (s) */
    int lvl_grant;           /* 1: Msg3 and data use a per-level grant chosen from the candidates below */
#define NG 6
    int g_n[NL]; double g_ttb[NL * NG], g_req[NL * NG]; int g_units[NL * NG];
    int bar_obs;             /* 1: receiver-observable controller inputs */
    int bi_rule;             /* 1: backoff only after a decoded backoff indicator */
    int cr_on_success;       /* 1: contention-resolution timer on the successful Msg3 path */
    double msg3_dmax;        /* largest extra Msg3 delay a response grant can signal (s); 0: unlimited */
    int rar_defer;           /* v2.2: a preamble whose Msg3 does not fit is answered in a later response PDU of the window */
} Cfg;

typedef struct {
    double W, W_ok, W_del, W_conf, W_e, W_lat;     /* weighted sums over counted messages */
    double W_cause[9];
    double W_lvl[NL], W_lvl_ok[NL], W_lvl_blk[NL];
    double n_arr, n_counted, n_occ_used, n_pre, n_coll, n_pdu, n_late, n_bar_ev, n_defer;
    double dl_busy, ul_busy, max_dl_wait, dl_jobs, inversions, n_grant, n_grant_tx, n_fin;
    double bar_mean[NL], t_ctrl;
    double unfinished, viol_fifo, viol_win, coll_exp, coll_obs;
    /* per-step traces (allocated by caller, n_steps each, may be NULL) */
    double *tr_arr, *tr_dl, *tr_late, *tr_ok, *tr_bar, *tr_w;
    double *lat_hist;              /* weighted uplink latency of delivered messages, LH_N log bins (may be NULL) */
    /* v2.2 */
    double n_cr_exp, n_stale_fin, n_stale_grant, n_stale_pre, n_dup_ul, n_notx, n_ul_full;
    double viol_cr, viol_open;     /* finals received after the device's timer; responses before the window opens */
    double *ev_log; double ev_cap, n_ev;   /* replay log: rows of 8 doubles (may be NULL) */
    double n_rar_defer;            /* responses moved to a later PDU of their window */
} Out;
#define LH_N 2400                 /* v2.2: 400 bins per decade from 0.01 s (0.58 % resolution) */
static inline int lh_bin(double x) { if (x < 0.01) return 0; int b = (int)floor((log10(x) + 2.0) * 400.0) + 1; return b < LH_N ? b : LH_N - 1; }

enum { C_OK, C_SNR, C_DOP, C_COLL, C_NOCOV, C_BLOCK, C_EXP, C_DL, C_ACQ };

/* ------------------------------------------------------------------ RNG */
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

/* block fading with a small cache of recent blocks */
typedef struct { long idx[RING]; float val[RING]; int pos; double ph; } Fade;
static void fade_init(Fade *f, double ph) { for (int i = 0; i < RING; i++) f->idx[i] = -1; f->pos = 0; f->ph = ph; }
static double fade_blk(Fade *f, Rng *r, long b, double kdb) {
    for (int i = 0; i < RING; i++) if (f->idx[i] == b) return f->val[i];
    double v = rician(r, kdb); f->idx[f->pos] = b; f->val[f->pos] = (float)v; f->pos = (f->pos + 1) % RING; return v;
}
static double fade_avg(Fade *f, Rng *r, double t0, double t1, double coh, double kdb) {
    t0 += f->ph; t1 += f->ph;                         /* per-message phase of the block grid (as lorasim) */
    long b0 = (long)floor(t0 / coh), b1 = (long)floor(t1 / coh);
    if (t1 <= t0) return fade_blk(f, r, b0, kdb);
    if ((b1 + 1) * coh - t1 >= coh - 1e-12) b1--;
    if (b1 < b0) b1 = b0;
    double a = 0, d = t1 - t0;
    for (long b = b0; b <= b1; b++) {
        double ov = fmin(t1, (b + 1) * coh) - fmax(t0, b * coh);
        if (ov > 0) a += fade_blk(f, r, b, kdb) * ov;
    }
    return a / d;
}

/* ------------------------------------------------------------------ messages */
typedef struct {
    int rec, step, l, a_l, n, tb, harq, kk, last_why, counted, alive, started;
    double gt, ta, lim, ac, acc, e, t_mark, u_tx, t_tb, w, lat;
    double t_cr; int ul_got, bi, units; double lat_ul, req;
    Rng rng; Fade ful, fdl;
} Msg;

static Msg *M; static int n_m, cap_m; static int *freel; static int n_free;
static int new_msg(void) {
    if (n_free) return freel[--n_free];
    if (n_m == cap_m) { cap_m = cap_m ? 2 * cap_m : 65536; M = realloc(M, cap_m * sizeof(Msg)); freel = realloc(freel, cap_m * sizeof(int)); }
    return n_m++;
}

/* ------------------------------------------------------------------ events */
enum { E_STEP, E_OCC, E_ACC, E_REACC, E_RAR, E_ULDONE, E_GRANT, E_FIN, E_CTRL };
typedef struct { double t; uint64_t seq; int type, id, aux; } Ev;
static Ev *H; static int n_h, cap_h; static uint64_t seqc;
static void push(double t, int type, int id, int aux) {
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

/* RAR jobs */
typedef struct { int l, npre; double t_end, rtt, t_o; int *cnt, *mem; } Job;
static Job *J; static int n_j, cap_j; static int *jfree; static int n_jfree;
static int new_job(void) {
    if (n_jfree) return jfree[--n_jfree];
    if (n_j == cap_j) { cap_j = cap_j ? 2 * cap_j : 4096; J = realloc(J, cap_j * sizeof(Job)); jfree = realloc(jfree, cap_j * sizeof(int)); }
    return n_j++;
}

/* pending per level */
typedef struct { int *v; int n, cap; } Vec;
static Vec pend[NL];
static void vpush(Vec *v, int x) { if (v->n == v->cap) { v->cap = v->cap ? 2 * v->cap : 1024; v->v = realloc(v->v, v->cap * sizeof(int)); } v->v[v->n++] = x; }

/* ------------------------------------------------------------------ state */
static const Cfg *C; static Out *O; static Rng G;
static double dl_free, last_dl_arr, *ul_free;
/* Standard NB-IoT access barring (TS 36.331 5.3.3.14):
   - ab-PerNRSRP: nr_bar = 0 (off), 1 (thresh2: devices below the second NRSRP threshold, i.e. initial level 2,
     are barred; admitted devices consider only NPRACH levels 0 and 1 configured) or 2 (thresh1: levels 1 and 2
     barred; only level 0 configured);
   - ab-BarringBitmap over access classes 0..9: k_ac classes barred, applied to every device not barred by
     ab-PerNRSRP. The barred classes rotate by one class at every update (rot), so no class is barred for long. */
static int nr_bar, k_ac, rot;
static inline int barred(double ac, int l) {
    if (l >= C->L - nr_bar) return 1;
    if (k_ac <= 0) return 0; if (k_ac >= 10) return 1;
    int c = (int)(ac * 10); if (c > 9) c = 9;
    return ((c - rot) % 10 + 10) % 10 < k_ac;
}
static double w_busy, w_late, w_sent, w_ul;      /* controller window accumulators */
static double w_att[NL], w_col[NL];

static inline int stepof(double t) { int j = (int)floor(t / C->dt); return j < 0 ? 0 : (j >= C->n_steps ? C->n_steps - 1 : j); }
static inline double rtt_at(double t) { return C->rtt[stepof(t)]; }

static void charge(Msg *m, double I, double a, double b) {
    if (a < m->ta) a = m->ta; if (b > m->lim) b = m->lim;
    if (b > a) m->e += I * (b - a);
}

static double bo(Msg *m) { return (!C->bi_rule || m->bi) ? ur(&m->rng) * C->backoff_s : 0.0; }
static inline double align(double t, double T) { return T > 0 ? ceil(t / T - 1e-9) * T : t; }
static void ev_log(double a, double b, double c, double d, double e, double f, double g, double h) {
    if (!O->ev_log || O->n_ev >= O->ev_cap) return;
    double *r = O->ev_log + 8 * (long)O->n_ev; r[0] = a; r[1] = b; r[2] = c; r[3] = d; r[4] = e; r[5] = f; r[6] = g; r[7] = h;
    O->n_ev += 1;
}

static void finish(int id, int cause, int deliv, double lat, int conf) {
    Msg *m = &M[id];
    if (!m->alive) return;
    m->alive = 0;
    if (m->ul_got) {                       /* the network already holds the data: delivered, maybe unconfirmed */
        if (!deliv) { deliv = 1; conf = 0; cause = C_OK; }
        lat = m->lat_ul;
    }
    if (m->counted) {
        double w = m->w;
        O->W += w; O->W_cause[cause] += w; O->W_e += w * m->e;
        if (deliv) { O->W_del += w; O->W_lat += w * lat; if (lat <= C->deadline + 1e-9) O->W_ok += w; if (conf) O->W_conf += w;
                     if (O->lat_hist) O->lat_hist[lh_bin(lat)] += w; }
        if (O->tr_ok && deliv && lat <= C->deadline + 1e-9) O->tr_ok[m->step] += w;
        if (C->r_acq[m->rec]) {                         /* by initial coverage level */
            int l0 = C->r_l0[m->rec];
            O->W_lvl[l0] += w; if (cause == C_BLOCK) O->W_lvl_blk[l0] += w;
            if (deliv && lat <= C->deadline + 1e-9) O->W_lvl_ok[l0] += w;
        }
        if (O->tr_w) O->tr_w[m->step] += w;
    }
    freel[n_free++] = id;
}
static int lim_cause(Msg *m) { return (C->cend[m->step] <= m->gt + C->deadline) ? C_NOCOV : C_EXP; }

static double last_end = -1e30;
static double cum_dl;                               /* scheduled downlink busy time since the start */
static void dl_note(double t_arr, double s0, double dur) {
    if (s0 < t_arr - 1e-9 || s0 < last_end - 1e-9) O->viol_fifo += 1;   /* 1 ns: occasion alignment rounds by up to 3e-11 s */
    last_end = s0 + dur;
    if (t_arr < last_dl_arr - 1e-12) O->inversions += 1;
    last_dl_arr = t_arr;
    if (s0 - t_arr > O->max_dl_wait) O->max_dl_wait = s0 - t_arr;
    O->dl_busy += dur; w_busy += dur; cum_dl += dur; O->dl_jobs += 1;
    if (O->tr_dl) O->tr_dl[stepof(s0)] += dur;
}

/* uplink pool: m units for dur (gNB time) at the earliest x >= e; returns x */
static int cmpd(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }
static double cum_ul;
static double ul_peek(int units, double e) {       /* earliest start without reserving */
    int S = C->ul_units; if (units > S) units = S; if (units < 1) units = 1;
    static double tmp[4096];
    for (int i = 0; i < S; i++) tmp[i] = ul_free[i];
    qsort(tmp, S, sizeof(double), cmpd);
    return fmax(e, tmp[units - 1]);
}
static double ul_reserve(int units, double e, double dur) {
    int S = C->ul_units; if (units > S) units = S; if (units < 1) units = 1;
    static double tmp[4096]; static int idx[4096];
    for (int i = 0; i < S; i++) tmp[i] = ul_free[i];
    qsort(tmp, S, sizeof(double), cmpd);
    double x = fmax(e, tmp[units - 1]);
    int k = 0;   /* take the units with the latest free time not after x (best fit), then earliest */
    for (int i = 0; i < S && k < units; i++) if (ul_free[i] <= x) idx[k++] = i;
    for (int i = 0; i < k; i++) ul_free[idx[i]] = x + dur;
    O->ul_busy += units * dur; w_ul += units * dur; cum_ul += units * dur;
    return x;
}

/* ------------------------------------------------------------------ procedure steps */
static void fail_or_retry(int id, double t_next, int why);

static void start_access(int id, double t) {          /* RA procedure start: barring check */
    Msg *m = &M[id];
    if (t >= m->lim) { finish(id, m->n ? m->last_why : lim_cause(m), 0, 0, 0); return; }
    if (C->bar_mode && barred(m->ac, m->l)) {
        O->n_bar_ev += 1;
        double nx = t + C->bar_retry_s * (0.7 + 0.6 * ur(&m->rng));
        if (nx >= m->lim) { finish(id, C_BLOCK, 0, 0, 0); return; }
        O->n_defer += 1;
        push(nx, E_ACC, id, 0); return;
    }
    m->started = 1; m->t_mark = t;
    vpush(&pend[m->l], id);
}

static void retry_level(Msg *m) {
    if (m->a_l < C->ce_attempts) return;
    int up = -1;
    int top = C->bar_mode ? C->L - nr_bar : C->L;       /* levels the device considers configured */
    if (m->l + 1 < top) up = m->l + 1;
    if (up >= 0) { m->l = up; m->a_l = 0; }
}

static void fail_or_retry(int id, double t_next, int why) {
    Msg *m = &M[id];
    m->last_why = why;
    if (m->n >= C->rach_max) { finish(id, why, 0, 0, 0); return; }
    retry_level(m);
    if (t_next >= m->lim) { finish(id, why, 0, 0, 0); return; }
    push(t_next, E_REACC, id, 0);
}

/* v2.2: the response grant of level l: among the level's candidate allocations (each closes the level's design
   link), the one that ends first given the uplink pool, starting within the grant's largest delay; -1 if none */
static int pick_grant(int l, double e) {
    int best = -1; double fin = 1e300;
    for (int i = 0; i < C->g_n[l]; i++) {
        int k = l * NG + i; double x = ul_peek(C->g_units[k], e);
        if (C->msg3_dmax > 0 && x > e + C->msg3_dmax + 1e-12) continue;
        double f = x + C->g_ttb[k] * C->ul_dil;
        if (f < fin - 1e-12) { fin = f; best = k; }
    }
    return best;
}
static void cr_expire(int id, int why) {                       /* contention-resolution timer expired at the device */
    Msg *m = &M[id];
    O->n_cr_exp += 1;
    charge(m, C->i_idle, m->t_mark, m->t_cr); m->t_mark = m->t_cr;
    fail_or_retry(id, m->t_cr + bo(m), why);
}

static void ul_attempt(int id, double e_gnb, double rtt) {   /* reserve and transmit one TB attempt */
    Msg *m = &M[id];
    double x = C->cr_on_success ? ul_peek(m->units, e_gnb) : ul_reserve(m->units, e_gnb, m->t_tb * C->ul_dil);
    double u = x - rtt / 2;
    charge(m, C->i_idle, m->t_mark, u);
    if (u + m->t_tb > m->lim) { O->n_notx += 1; finish(id, lim_cause(m), 0, 0, 0); return; }   /* the device does not transmit */
    if (C->cr_on_success) ul_reserve(m->units, e_gnb, m->t_tb * C->ul_dil);   /* v2.2: no reservation for a transmission that cannot happen */
    charge(m, C->i_tx, u, u + m->t_tb);
    double fd = fade_avg(&m->ful, &m->rng, u, u + m->t_tb, C->coh, C->r_k[m->rec]);
    m->acc += pow(10, (C->r_cn0[m->rec] + 10 * log10(fmax(fd, 1e-12))) / 10);
    m->u_tx = u; m->t_mark = u + m->t_tb; m->harq++;
    if (m->tb == 0 && C->cr_on_success) m->t_cr = u + m->t_tb + rtt + C->cr_timer[m->l];   /* (re)started per Msg3 TX */
    push(x + m->t_tb, E_ULDONE, id, 0);
}

static void access_ok(int id, double t_r, double t_m3, double rtt, int gk) {
    Msg *m = &M[id];
    if (!C->r_ulok[m->rec]) { finish(id, C->r_ulwhy[m->rec], 0, 0, 0); return; }
    if (!C->edt) m->e += C->setup_extra;
    if (C->lvl_grant) { m->t_tb = C->g_ttb[gk]; m->units = C->g_units[gk]; m->req = C->g_req[gk]; }
    else { m->t_tb = C->r_ttb[m->rec]; m->units = C->r_units[m->rec]; m->req = C->r_req[m->rec]; }
    m->tb = 0; m->harq = 0; m->acc = 0; m->t_mark = t_r;
    ul_attempt(id, t_m3 + rtt / 2, rtt);
}

static double o_grant[NL], o_fail[NL];             /* observable: responded preambles and failed Msg3 */
static void do_occ(int l, double t_o) {
    Vec *p = &pend[l];
    push(t_o + C->period[l], E_OCC, l, 0);
    if (!p->n) return;
    double t_end = t_o + C->pre_dur[l], rtt = rtt_at(t_o);
    int n0 = p->n, n = 0; int *ids = malloc(n0 * sizeof(int));
    for (int i = 0; i < n0; i++) {                   /* a device whose preamble would end after its limit stays silent */
        int id = p->v[i]; Msg *m = &M[id];
        if (!m->alive) continue;
        if (t_end > m->lim) { O->n_stale_pre += 1; finish(id, m->n ? m->last_why : lim_cause(m), 0, 0, 0); continue; }
        ids[n++] = id;
    }
    p->n = 0;
    if (!n) { free(ids); return; }
    O->n_occ_used += 1;
    int P = C->npre[l];
    int *pre = malloc(n * sizeof(int)), *cnt = calloc(P, sizeof(int)), *dt_ = calloc(P, sizeof(int));
    for (int i = 0; i < n; i++) {
        Msg *m = &M[ids[i]];
        charge(m, C->i_idle, m->t_mark, t_o); charge(m, C->i_tx, t_o, t_end);
        m->n++; m->a_l++; O->n_pre += 1;
        pre[i] = ri(&G, P); cnt[pre[i]]++;
        if ((C->r_det[m->rec] >> l) & 1) dt_[pre[i]]++;
    }
    w_att[l] += n;
    for (int i = 0; i < n; i++) if (cnt[pre[i]] > 1) { w_col[l] += 1; O->coll_obs += 1; }
    O->coll_exp += n * (1 - pow(1 - 1.0 / P, n - 1));   /* exact conditional on n uniform choices */
    double w_open = t_end + rtt + C->ra_off[l], w_end = w_open + C->ra_win[l];
    int nd = 0; for (int q = 0; q < P; q++) if (dt_[q]) nd++;
    for (int i = 0; i < n; i++) if (!dt_[pre[i]]) {        /* nothing detected on this preamble */
        Msg *m = &M[ids[i]];
        charge(m, C->i_idle, t_end, w_open); charge(m, C->i_rx, w_open, w_end);
        m->t_mark = w_end;
        if (nd) m->bi = 1;                             /* a response PDU for this occasion carries the indicator */
        int det = (C->r_det[m->rec] >> l) & 1;
        fail_or_retry(ids[i], w_end + bo(m), det ? C_DL : C_SNR);
    }
    if (nd) {
        int jid = new_job(); Job *jb = &J[jid];
        jb->l = l; jb->npre = nd; jb->t_end = t_end; jb->rtt = rtt; jb->t_o = t_o;
        jb->cnt = malloc(nd * sizeof(int)); int nm = 0;
        int *ord = malloc(nd * sizeof(int)), k = 0;
        for (int q = 0; q < P; q++) if (dt_[q]) ord[k++] = q;
        for (int i = nd - 1; i > 0; i--) { int j = ri(&G, i + 1); int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
        for (int q = 0; q < nd; q++) nm += cnt[ord[q]];
        jb->mem = malloc(nm * sizeof(int)); int pos = 0;
        for (int q = 0; q < nd; q++) {
            jb->cnt[q] = cnt[ord[q]];
            for (int i = 0; i < n; i++) if (pre[i] == ord[q]) jb->mem[pos++] = ids[i];
        }
        free(ord);
        push(w_open - rtt / 2, E_RAR, jid, 0);         /* the base station may answer from the window opening */
    }
    free(ids); free(pre); free(cnt); free(dt_);
}

static void do_rar(int jid, double t_g) {
    Job *jb = &J[jid]; int l = jb->l; double rtt = jb->rtt;
    double s0 = align(fmax(t_g, dl_free), C->pd_T[l]);
    if (s0 < t_g - 1e-9 || s0 < last_end - 1e-9) O->viol_fifo += 1;
    double w_open = jb->t_end + rtt + C->ra_off[l], w_end = w_open + C->ra_win[l];
    double t_pdu = s0, used = 0;
    int nmax = C->rar_nmax[l], pos = 0, q = 0;
    if (t_g < last_dl_arr - 1e-12) O->inversions += 1;
    last_dl_arr = t_g;
    if (s0 - t_g > O->max_dl_wait) O->max_dl_wait = s0 - t_g;
    while (q < jb->npre) {
        int sz = jb->npre - q < nmax ? jb->npre - q : nmax;
        int late = t_pdu + rtt / 2 + C->ctrl_s[l] > w_end;
        O->n_pdu += 1; w_sent += 1;
        if (late) { O->n_late += 1; w_late += 1; if (O->tr_late) O->tr_late[stepof(t_g)] += 1; }
        double dur = C->rar_sf[l * NRAR + sz] * 1e-3 / C->avail, req = C->rar_req[l * NRAR + sz];
        double t_rx = t_pdu + rtt / 2;
        if (!late) { o_grant[l] += sz; ev_log(1, l, jb->t_end, rtt, t_rx, t_rx + C->ctrl_s[l], C->reps[l], jb->t_o); }
        for (int a = 0; a < sz; a++, q++) {
            int c = jb->cnt[q]; int *mm = jb->mem + pos; pos += c;
            if (!late && C->rar_defer && C->lvl_grant && C->msg3_dmax > 0) {
                /* the base station knows its uplink calendar: when no Msg3 resource fits this PDU's grant delay, it
                   leaves the preamble out and answers it in a later response PDU of the same window [TS 36.321 5.1.4] */
                double t_m30 = t_pdu + rtt / 2 + dur + C->msg3_k0;
                if (pick_grant(l, t_m30 + rtt / 2) < 0) {
                    double xb = 1e300;
                    for (int i = 0; i < C->g_n[l]; i++) { double x = ul_peek(C->g_units[l * NG + i], t_m30 + rtt / 2); if (x < xb) xb = x; }
                    double d1 = C->rar_sf[l * NRAR + 1] * 1e-3 / C->avail;
                    double t2 = xb - rtt - d1 - C->msg3_k0;
                    if (t2 + rtt / 2 + C->ctrl_s[l] <= w_end) {
                        int j2 = new_job(); jb = &J[jid]; Job *jn = &J[j2];
                        jn->l = l; jn->npre = 1; jn->t_end = jb->t_end; jn->rtt = rtt; jn->t_o = jb->t_o;
                        jn->cnt = malloc(sizeof(int)); jn->cnt[0] = c;
                        jn->mem = malloc(c * sizeof(int)); for (int i = 0; i < c; i++) jn->mem[i] = mm[i];
                        push(fmax(t2, t_pdu), E_RAR, j2, 0);
                        O->n_rar_defer += 1; o_grant[l] -= 1;
                        continue;
                    }
                }
            }
            int dec[64]; int nd = 0;
            for (int i = 0; i < c; i++) {
                Msg *m = &M[mm[i]];
                int ok = 0;
                if (!late) {
                    double fd = fade_avg(&m->fdl, &m->rng, t_rx, t_rx + dur, C->coh, C->r_k[m->rec]);
                    ok = C->r_snrdl[m->rec] + 10 * log10(fmax(fd, 1e-12)) >= req;
                    if (ok) m->bi = 1;
                }
                if (ok && nd < 64) dec[nd++] = mm[i];
                else {
                    charge(m, C->i_idle, jb->t_end, w_open); charge(m, C->i_rx, w_open, w_end); m->t_mark = w_end;
                    fail_or_retry(mm[i], w_end + bo(m), C_DL);
                }
            }
            double t_r = t_rx + dur + C->gap, t_m3 = t_rx + dur + C->msg3_k0;
            int nd0 = nd, gk = -1;
            if (nd >= 1 && C->lvl_grant) gk = pick_grant(l, t_m3 + rtt / 2);
            if (nd >= 1 && C->msg3_dmax > 0) {             /* v2.2: the response grant fixes the Msg3 time */
                int un = C->lvl_grant ? (gk >= 0 ? C->g_units[gk] : 0) : C->r_units[M[dec[0]].rec];
                if ((C->lvl_grant && gk < 0) || (!C->lvl_grant && ul_peek(un, t_m3 + rtt / 2) > t_m3 + rtt / 2 + C->msg3_dmax + 1e-12)) {
                    O->n_ul_full += 1;                     /* no uplink resource within the grant's delay: not granted */
                    for (int i = 0; i < nd; i++) { Msg *m = &M[dec[i]];
                        charge(m, C->i_idle, jb->t_end, w_open); charge(m, C->i_rx, w_open, w_end); m->t_mark = w_end;
                        fail_or_retry(dec[i], w_end + bo(m), C_DL); }
                    nd = 0;
                }
            }
            if (nd == 1) {
                Msg *m = &M[dec[0]];
                charge(m, C->i_idle, jb->t_end, w_open); charge(m, C->i_rx, w_open, t_r);
                if (t_m3 > m->lim) finish(dec[0], lim_cause(m), 0, 0, 0);
                else access_ok(dec[0], t_r, t_m3, rtt, gk);
            }
            if (!late && nd0 != 1) o_fail[l] += 1;        /* the base station sees no decodable Msg3 */
            if (nd > 1) {                                 /* Msg3 collision on the shared grant */
                O->n_coll += 1;
                double m3; int units;
                if (C->lvl_grant) { m3 = C->g_ttb[gk]; units = C->g_units[gk]; }
                else { m3 = 0; for (int i = 0; i < nd; i++) if (C->r_ulok[M[dec[i]].rec]) { m3 = C->r_ttb[M[dec[i]].rec]; break; }
                       units = C->r_units[M[dec[0]].rec]; }
                double x = m3 > 0 ? ul_reserve(units, t_m3 + rtt / 2, m3 * C->ul_dil) : t_m3 + rtt / 2;
                double u = x - rtt / 2;
                double crw = C->cr_timer[l] + (C->cr_on_success ? rtt : 0.0);
                for (int i = 0; i < nd; i++) {
                    Msg *m = &M[dec[i]];
                    charge(m, C->i_idle, jb->t_end, w_open); charge(m, C->i_rx, w_open, t_r);
                    charge(m, C->i_idle, t_r, u);
                    double mm3 = (C->lvl_grant || C->r_ulok[m->rec]) ? m3 : 0;
                    charge(m, C->i_tx, u, u + mm3);
                    charge(m, C->i_rx, u + mm3, u + mm3 + crw);
                    m->t_mark = u + mm3 + crw;
                    fail_or_retry(dec[i], m->t_mark + bo(m), C_COLL);
                }
            }
        }
        if (!late) {
            if (t_pdu + rtt / 2 < w_open - 1e-9) O->viol_open += 1;
            if (t_pdu + rtt / 2 + C->ctrl_s[l] > w_end + 1e-9) O->viol_win += 1;
            t_pdu += dur; used += dur;
        }
    }
    dl_free = s0 + used; last_end = dl_free;
    O->dl_busy += used; w_busy += used; cum_dl += used; O->dl_jobs += 1;
    if (O->tr_dl) O->tr_dl[stepof(s0)] += used;
    free(jb->cnt); free(jb->mem); jfree[n_jfree++] = jid;
}

static void do_uldone(int id, double t_g) {
    Msg *m = &M[id];
    double rtt = rtt_at(t_g);
    if (10 * log10(m->acc) >= m->req) {                  /* transport block decoded */
        m->tb++; m->harq = 0; m->acc = 0;
        if (m->tb >= C->r_ntb[m->rec]) {
            double lat = m->u_tx + m->t_tb + rtt_at(m->u_tx) / 2 + C->gd - m->gt;   /* reception at the network */
            if (m->ul_got) O->n_dup_ul += 1;
            else { m->ul_got = 1; m->lat_ul = lat; }
            m->kk = 0; m->t_mark = m->u_tx + m->t_tb;
            m->lat = m->lat_ul;
            push(t_g + C->harq_proc, E_FIN, id, 0);
            return;
        }
    } else if (m->harq >= C->harq_max) {
        if (C->cr_on_success && m->tb == 0) { cr_expire(id, C_SNR); return; }   /* Msg3 never decoded: the device waits for its timer */
        charge(m, C->i_idle, m->t_mark, m->t_mark + rtt); finish(id, C_SNR, 0, 0, 0); return; }
    m->kk = 0;
    push(t_g + C->harq_proc, E_GRANT, id, 0);
}

static void do_dl(int id, double t_g, int fin) {
    Msg *m = &M[id];
    double rtt = rtt_at(t_g);
    const double *sfv = fin ? C->r_fin_sf : C->r_dci_sf, *rqv = fin ? C->r_fin_req : C->r_dci_req;
    double sf = sfv[m->rec * C->n_esc + m->kk], req = rqv[m->rec * C->n_esc + m->kk];
    double dur = sf * 1e-3 / C->avail;
    double s0 = align(fmax(t_g, dl_free), C->pd_T[m->l]);
    double u0 = s0 + rtt / 2;
    int under_cr = C->cr_on_success && (fin || m->tb == 0);   /* final or Msg3 retransmission grant */
    if (under_cr && u0 + dur > m->t_cr + 1e-12) {      /* cannot reach the device before its timer expires: not sent */
        if (fin) O->n_stale_fin += 1; else O->n_stale_grant += 1;
        cr_expire(id, C_DL); return;
    }
    dl_free = s0 + dur;
    dl_note(t_g, s0, dur);
    if (fin) O->n_fin += 1; else O->n_grant_tx += 1;
    int got = 0;
    if (u0 + dur <= m->lim) {
        double fd = fade_avg(&m->fdl, &m->rng, u0, u0 + dur, C->coh, C->r_k[m->rec]);
        got = C->r_snrdl[m->rec] + 10 * log10(fmax(fd, 1e-12)) >= req;
    }
    charge(m, C->i_idle, m->t_mark, u0); charge(m, C->i_rx, u0, u0 + dur + C->gap); m->t_mark = u0 + dur + C->gap;
    if (fin) {
        double lat = m->lat;
        if (got) {
            if (under_cr) { if (u0 + dur > m->t_cr + 1e-9) O->viol_cr += 1;
                            ev_log(2, m->l, m->u_tx + m->t_tb, rtt_at(m->u_tx), C->cr_timer[m->l], u0, u0 + dur, C->reps[m->l]); }
            if (!C->rai) charge(m, C->i_idle, m->t_mark, m->t_mark + C->inact_s);
            finish(id, C_OK, 1, lat, 1); return;
        }
        if (++m->kk >= C->n_esc || u0 + dur > m->lim) { if (!C->rai) charge(m, C->i_idle, m->t_mark, m->t_mark + C->inact_s); finish(id, C_OK, 1, lat, 0); return; }
        push(s0 + dur + rtt + C->harq_proc, E_FIN, id, 0); return;
    }
    if (u0 + dur > m->lim) { finish(id, lim_cause(m), 0, 0, 0); return; }
    if (m->kk == 0) O->n_grant += 1;
    if (got) {
        if (under_cr) ev_log(3, m->l, m->u_tx + m->t_tb, rtt_at(m->u_tx), C->cr_timer[m->l], u0, u0 + dur, C->reps[m->l]);
        ul_attempt(id, m->t_mark + rtt / 2, rtt); return;
    }
    /* the grant reserved uplink resources the device will not use */
    ul_reserve(m->units, u0 + dur + C->gap + rtt / 2, m->t_tb * C->ul_dil);
    if (++m->kk >= C->n_esc) { finish(id, C_DL, 0, 0, 0); return; }
    push(s0 + dur + rtt + C->harq_proc, E_GRANT, id, 0);
}

static double el_dl_prev, el_ul_prev;
static void do_ctrl(double t) {
    /* closed-loop control of the two standard knobs, one step per update:
       - preamble contention above coll_hi: one more access class barred; below coll_lo with no link overload:
         one fewer. Information-rich controller (bar_obs = 0): fraction of preamble transmissions that shared their
         preamble. Observable controller (bar_obs = 1): fraction of responded preambles whose Msg3 the base
         station could not decode, with the thresholds mapped to the same offered load;
       - downlink or uplink overload (utilisation above bar_hi, late responses above late_hi, uplink above
         ul_hi): ab-PerNRSRP one step deeper; both links below bar_lo without late responses: one step back.
         Observable controller: utilisation is the busy time that elapsed in the window, not scheduled work. */
    push(t + C->bar_T, E_CTRL, 0, 0);
    double U, ul;
    if (C->bar_obs) {
        double el_dl = cum_dl - fmax(0.0, dl_free - t), el_ul = cum_ul;
        for (int i = 0; i < C->ul_units; i++) el_ul -= fmax(0.0, ul_free[i] - t);
        U = (el_dl - el_dl_prev) / C->bar_T; ul = (el_ul - el_ul_prev) / (C->ul_units * C->bar_T);
        el_dl_prev = el_dl; el_ul_prev = el_ul;
    } else { U = w_busy / C->bar_T; ul = w_ul / (C->ul_units * C->bar_T); }
    double lf = w_sent > 0 ? w_late / w_sent : 0;
    int link_over = U > C->bar_hi || lf > C->late_hi || ul > C->ul_hi;
    int link_low = U < C->bar_lo && lf <= 0.0 && ul < C->bar_lo;
    double cf = 0;
    for (int l = 0; l < C->L; l++) {
        if (C->bar_obs) { if (o_grant[l] >= 20 && o_fail[l] / o_grant[l] > cf) cf = o_fail[l] / o_grant[l]; }
        else if (w_att[l] >= 20 && w_col[l] / w_att[l] > cf) cf = w_col[l] / w_att[l];
    }
    if (cf > C->coll_hi) { if (k_ac < 10) k_ac++; }
    else if (cf < C->coll_lo && !link_over) { if (k_ac > 0) k_ac--; }
    if (link_over) { if (nr_bar < C->L - 1) nr_bar++; }
    else if (link_low) { if (nr_bar > 0) nr_bar--; }
    rot = (rot + 1) % 10;
    w_busy = w_late = w_sent = w_ul = 0;
    for (int l = 0; l < NL; l++) { w_att[l] = 0; w_col[l] = 0; o_grant[l] = 0; o_fail[l] = 0; }
    if (t >= C->win_lo && t < C->win_hi) {
        O->bar_mean[0] += k_ac / 10.0; O->bar_mean[1] += nr_bar >= 1; O->bar_mean[2] += nr_bar >= 2; O->t_ctrl += 1;
    }
    if (O->tr_bar) O->tr_bar[stepof(t)] = k_ac / 10.0 + nr_bar;
}

static uint64_t msg_serial;
static void do_step(int j, double t) {
    if (j + 1 < C->n_steps && (j + 1) * C->dt < C->t1) push((j + 1) * C->dt, E_STEP, j + 1, 0);
    double lam = C->lam1[j] * C->scale;
    /* broad footprints (v2.1): probes at the site's release rate, background at the smoothed footprint rate */
    double lamp = C->fp ? C->lam_probe[j] * C->scale * C->probe_q : 0.0;
    if (C->fp) lam *= 1.0 - C->probe_q;
    if (lam <= 0 && lamp <= 0) return;
    long n_pr = C->fp ? poisson(&G, lamp * C->dt) : 0;
    long n = n_pr + poisson(&G, lam * C->dt);
    int nw = C->wait_off[j + 1] - C->wait_off[j];
    int b0 = C->ebin[j];
    for (long i = 0; i < n; i++) {
        int id = new_msg(); Msg *m = &M[id];
        memset(m, 0, sizeof(Msg));
        uint64_t sd = C->seed * 0x9E3779B97F4A7C15ULL ^ (++msg_serial * 0xD1B54A32D192ED03ULL);
        m->rng.s = sm64(&sd); fade_init(&m->ful, ur(&m->rng) * C->coh); fade_init(&m->fdl, ur(&m->rng) * C->coh);
        double span = fmin(C->dt, C->cend[j] - C->pre_s - t);   /* schedules start only where sync and GNSS fit */
        if (span <= 0) span = C->dt;
        double ts = t + ur(&G) * span;
        int probe = C->fp ? i < n_pr : 1, b = b0;
        double wait = (probe && nw > 0) ? C->wait_val[C->wait_off[j] + ri(&m->rng, nw)] : 0.0;
        m->gt = ts - wait; m->step = j; m->alive = 1;
        if (!probe) {                                    /* background device somewhere in the footprint */
            double u = ur(&G); b = 0;
            while (b < C->n_bins - 1 && C->fp_cdf[b] < u) b++;
        }
        int nb = C->bin_off[b + 1] - C->bin_off[b];
        m->counted = probe && m->gt >= C->win_lo && m->gt < C->win_hi; m->w = C->wgt[j];
        m->rec = C->bin_off[b] + ri(&m->rng, nb);
        m->ta = ts + C->pre_s; m->lim = fmin(C->cend[j], m->gt + C->deadline);
        m->e = C->q0; m->ac = ur(&m->rng); m->t_tb = C->r_ttb[m->rec];
        O->n_arr += 1; if (m->counted) O->n_counted += 1;
        if (O->tr_arr) O->tr_arr[j] += 1;
        if (!C->r_acq[m->rec]) { finish(id, C_ACQ, 0, 0, 0); continue; }
        m->l = C->r_l0[m->rec];
        if (C->r_ulok[m->rec]) {                           /* residual Doppler after pre-compensation */
            double fo = C->resid_ppm * 1e-6 * C->f_hz + fabs(C->fdr[j]) * C->precomp_s;
            if (fo > C->max_fo_frac * C->r_scs[m->rec]) { finish(id, C_DOP, 0, 0, 0); continue; }
        }
        if (m->ta >= m->lim) { finish(id, lim_cause(m), 0, 0, 0); continue; }
        push(m->ta, E_ACC, id, 0);
    }
}

int cellsim_run(const Cfg *cfg, Out *out) {
    C = cfg; O = out;
    n_m = n_free = 0; n_h = 0; seqc = 0; n_j = n_jfree = 0; msg_serial = 0;
    for (int l = 0; l < NL; l++) pend[l].n = 0;
    nr_bar = k_ac = rot = 0;
    G.s = cfg->seed * 0xA24BAED4963EE407ULL + 12345; G.has = 0;
    dl_free = -1e30; last_dl_arr = -1e30; last_end = -1e30;
    ul_free = calloc(cfg->ul_units, sizeof(double));
    for (int i = 0; i < cfg->ul_units; i++) ul_free[i] = -1e30;
    w_busy = w_late = w_sent = w_ul = 0; cum_dl = cum_ul = el_dl_prev = el_ul_prev = 0;
    for (int l = 0; l < NL; l++) { w_att[l] = 0; w_col[l] = 0; o_grant[l] = 0; o_fail[l] = 0; }
    int j0 = (int)floor(cfg->t0 / cfg->dt); if (j0 < 0) j0 = 0;
    push(j0 * cfg->dt, E_STEP, j0, 0);
    for (int l = 0; l < cfg->L; l++) push(ceil(cfg->t0 / cfg->period[l]) * cfg->period[l], E_OCC, l, 0);
    if (cfg->bar_mode) push(cfg->t0, E_CTRL, 0, 0);
    while (n_h) {
        Ev e = pop();
        if (e.t > cfg->t1) break;
        switch (e.type) {
        case E_STEP: do_step(e.id, e.t); break;
        case E_OCC: do_occ(e.id, e.t); break;
        case E_ACC: if (M[e.id].alive) start_access(e.id, e.t); break;
        case E_REACC: { Msg *m = &M[e.id]; if (m->alive) { if (e.t >= m->lim) finish(e.id, m->last_why, 0, 0, 0); else { charge(m, C->i_idle, m->t_mark, e.t); m->t_mark = e.t; vpush(&pend[m->l], e.id); } } break; }
        case E_RAR: do_rar(e.id, e.t); break;
        case E_ULDONE: if (M[e.id].alive) do_uldone(e.id, e.t); break;
        case E_GRANT: if (M[e.id].alive) do_dl(e.id, e.t, 0); break;
        case E_FIN: if (M[e.id].alive) do_dl(e.id, e.t, 1); break;
        case E_CTRL: do_ctrl(e.t); break;
        }
    }
    double unf = 0;
    for (int i = 0; i < n_m; i++) if (M[i].alive) { if (M[i].counted) unf += 1; finish(i, C_NOCOV, 0, 0, 0); }
    out->unfinished = unf;
    if (out->t_ctrl > 0) for (int l = 0; l < NL; l++) out->bar_mean[l] /= out->t_ctrl;
    for (int l = 0; l < NL; l++) { free(pend[l].v); pend[l].v = NULL; pend[l].cap = 0; }
    for (int i = 0; i < n_j; i++) { /* jobs still pending at t1 */ }
    free(ul_free); free(M); free(freel); free(H); free(J); free(jfree);
    M = NULL; freel = NULL; H = NULL; J = NULL; jfree = NULL; cap_m = cap_h = cap_j = 0;
    return 0;
}
