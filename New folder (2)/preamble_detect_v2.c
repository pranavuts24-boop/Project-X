/*
 * preamble_detect_v2.c
 * --------------------
 * ADS-B Preamble Detection at 6.144 MHz
 * Matches MATLAB adsb_decoder_fixed.m output exactly.
 *
 * Fix vs v1:
 *   - Cluster logic now matches MATLAB's "above" index approach
 *   - k jump after detection is correct (no off-by-one)
 *   - Template pulse boundaries verified against MATLAB
 *
 * Compile:
 *   gcc -O2 -Wall -std=c99 -o preamble_detect preamble_detect_v2.c -lm
 *
 * Run:
 *   ./preamble_detect your_file.txt
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

/* ============================================================
   CONSTANTS — must match MATLAB values exactly
   ============================================================ */
#define FS              6144000.0
#define FRAME_LEN       2050
#define HEADER_LEN      2
#define PAYLOAD_LEN     2048
#define PREAMBLE_SAMP   49
#define MIN_GAP_SAMP    737
#define MF_THRESH       0.40f
#define MAX_PEAKS       4096

/*
 * Pulse boundaries (0-indexed, exclusive end):
 *
 * MATLAB:  i0 = floor(start_us * 6.144) + 1  (1-based)
 *          i1 = floor(end_us   * 6.144)       (1-based)
 *          tmpl(i0:i1) = 1
 *
 * C 0-based equivalent:
 *   Pulse 1: 0.0us→0.5us  floor(0*6.144)=0   floor(0.5*6.144)=3  → idx 0,1,2
 *   Pulse 2: 1.0us→1.5us  floor(1*6.144)=6   floor(1.5*6.144)=9  → idx 6,7,8
 *   Pulse 3: 3.5us→4.0us  floor(3.5*6.144)=21 floor(4*6.144)=24  → idx 21,22,23
 *   Pulse 4: 4.5us→5.0us  floor(4.5*6.144)=27 floor(5*6.144)=30  → idx 27,28,29
 */
static const int PULSE_START[4] = {  0,  6, 21, 27 };
static const int PULSE_END[4]   = {  3,  9, 24, 30 };   /* exclusive */

/* ============================================================
   TYPES
   ============================================================ */
typedef struct {
    uint32_t k_peak;
    float    score;
    double   time_us;
} detection_t;

/* ============================================================
   BUILD TEMPLATE
   ============================================================ */
static float build_template(float *tmpl)
{
    int p, i;
    memset(tmpl, 0, PREAMBLE_SAMP * sizeof(float));
    for (p = 0; p < 4; p++)
        for (i = PULSE_START[p]; i < PULSE_END[p] && i < PREAMBLE_SAMP; i++)
            tmpl[i] = 1.0f;
    float ns = 0.0f;
    for (i = 0; i < PREAMBLE_SAMP; i++) ns += tmpl[i] * tmpl[i];
    return sqrtf(ns);
}

/* ============================================================
   MF SCORE AT POSITION k
   ============================================================ */
static float mf_score_at(const float *env, uint32_t k,
                          const float *tmpl, float tmpl_norm)
{
    float dot = 0.0f, le = 0.0f;
    int i;
    for (i = 0; i < PREAMBLE_SAMP; i++) {
        float e = env[k + i];
        dot += e * tmpl[i];
        le  += e * e;
    }
    float denom = sqrtf(le) * tmpl_norm;
    return (denom < 1e-10f) ? 0.0f : dot / denom;
}

/* ============================================================
   PARSE FILE
   ============================================================ */
static uint32_t parse_file(const char *fn, float **Io, float **Qo)
{
    FILE *fp = fopen(fn, "r");
    if (!fp) { fprintf(stderr, "Cannot open: %s\n", fn); return 0; }

    uint32_t total = 0;
    char buf[64];
    while (fgets(buf, sizeof(buf), fp)) total++;
    rewind(fp);
    printf("  Total lines : %u\n", total);

    uint32_t *raw = (uint32_t*)malloc(total * sizeof(uint32_t));
    if (!raw) { fclose(fp); return 0; }

    uint32_t k = 0;
    while (k < total && fgets(buf, sizeof(buf), fp)) {
        char *p = buf;
        while (*p == ' ' || *p == '\t') p++;
        raw[k++] = (*p == '\0' || *p == '\n' || *p == '\r')
                   ? 0u : (uint32_t)strtoul(p, NULL, 16);
    }
    fclose(fp);

    uint32_t n_full    = total / FRAME_LEN;
    uint32_t leftover  = total - n_full * FRAME_LEN;
    uint32_t n_partial = (leftover > HEADER_LEN) ? leftover - HEADER_LEN : 0;
    uint32_t n_total   = n_full * PAYLOAD_LEN + n_partial;

    printf("  Full frames : %u\n", n_full);
    printf("  IQ samples  : %u  (%.2f ms)\n", n_total, n_total / FS * 1000.0);

    float *I = (float*)malloc(n_total * sizeof(float));
    float *Q = (float*)malloc(n_total * sizeof(float));
    if (!I || !Q) { free(raw); return 0; }

    uint32_t iq = 0, li = 0, f, j;
    for (f = 0; f < n_full; f++) {
        li += HEADER_LEN;
        for (j = 0; j < PAYLOAD_LEN; j++) {
            uint32_t w  = raw[li++];
            int32_t  qr = (int32_t)(w >> 16);
            int32_t  ir = (int32_t)(w & 0xFFFF);
            if (qr >= 32768) qr -= 65536;
            if (ir >= 32768) ir -= 65536;
            I[iq] = (float)ir;
            Q[iq] = (float)qr;
            iq++;
        }
    }
    if (n_partial > 0) {
        li += HEADER_LEN;
        for (j = 0; j < n_partial && li < total; j++) {
            uint32_t w  = raw[li++];
            int32_t  qr = (int32_t)(w >> 16);
            int32_t  ir = (int32_t)(w & 0xFFFF);
            if (qr >= 32768) qr -= 65536;
            if (ir >= 32768) ir -= 65536;
            I[iq] = (float)ir;
            Q[iq] = (float)qr;
            iq++;
        }
    }
    free(raw);

    /* DC removal */
    double si = 0.0, sq = 0.0;
    for (j = 0; j < iq; j++) { si += I[j]; sq += Q[j]; }
    float dci = (float)(si / iq), dcq = (float)(sq / iq);
    for (j = 0; j < iq; j++) { I[j] -= dci; Q[j] -= dcq; }

    *Io = I; *Qo = Q;
    return iq;
}

/* ============================================================
   ENVELOPE
   ============================================================ */
static float* envelope(const float *I, const float *Q, uint32_t N)
{
    float *e = (float*)malloc(N * sizeof(float));
    if (!e) return NULL;
    uint32_t k;
    for (k = 0; k < N; k++)
        e[k] = sqrtf(I[k]*I[k] + Q[k]*Q[k]);
    return e;
}

/* ============================================================
   DETECT PREAMBLES
   Mirrors MATLAB logic:
     - scan every sample with mf_score_at()
     - when score >= threshold: find peak of the local cluster
       (cluster = consecutive samples above threshold, gap<=10)
     - enforce MIN_GAP_SAMP between stored peaks
     - after storing, jump k forward by MIN_GAP_SAMP
   ============================================================ */
static int detect_preambles(const float *env, uint32_t N,
                             const float *tmpl, float tmpl_norm,
                             detection_t *dets, int max_dets)
{
    int      n_det    = 0;
    int32_t  last_k   = -(int32_t)MIN_GAP_SAMP;
    uint32_t scan_end = N - PREAMBLE_SAMP - 1;
    uint32_t k        = 0;

    while (k <= scan_end) {

        float sc = mf_score_at(env, k, tmpl, tmpl_norm);

        if (sc < MF_THRESH) { k++; continue; }

        /*
         * Score crossed threshold.
         * Collect ALL consecutive samples that are either:
         *   - above threshold, OR
         *   - within a gap of <=10 samples from the last above-threshold sample
         * Keep track of the best (peak) position within this cluster.
         * This exactly matches MATLAB's cluster-of-"above" indices with
         * the gap>10 split condition.
         */
        float    best_sc     = sc;
        uint32_t best_k      = k;
        uint32_t last_above  = k;   /* last sample that was above threshold */

        uint32_t kk = k + 1;
        while (kk <= scan_end) {
            float sc2 = mf_score_at(env, kk, tmpl, tmpl_norm);
            if (sc2 >= MF_THRESH) {
                if (sc2 > best_sc) { best_sc = sc2; best_k = kk; }
                last_above = kk;
                kk++;
            } else {
                /* gap of (kk - last_above) samples below threshold */
                if ((kk - last_above) > 10) break;   /* cluster ended */
                kk++;
            }
        }

        /* Advance outer k past the cluster */
        k = kk;

        /* Enforce minimum gap */
        if ((int32_t)best_k - last_k < (int32_t)MIN_GAP_SAMP) continue;

        /* Store */
        if (n_det < max_dets) {
            dets[n_det].k_peak  = best_k;
            dets[n_det].score   = best_sc;
            dets[n_det].time_us = (double)best_k / FS * 1e6;
            n_det++;
        }
        last_k = (int32_t)best_k;

        /* Jump past minimum gap */
        if (k < best_k + MIN_GAP_SAMP)
            k = best_k + MIN_GAP_SAMP;
    }

    return n_det;
}

/* ============================================================
   MAIN
   ============================================================ */
int main(int argc, char *argv[])
{
    const char *fn = (argc >= 2) ? argv[1] : "adsb_data.txt";

    printf("=======================================================\n");
    printf("  ADS-B PREAMBLE DETECTION v2  |  Fs=6.144MHz\n");
    printf("  File: %s\n", fn);
    printf("=======================================================\n\n");

    /* Stage 1 */
    printf("Stage 1: Parsing...\n");
    float *I = NULL, *Q = NULL;
    uint32_t N = parse_file(fn, &I, &Q);
    if (!N) return 1;

    /* Stage 2 */
    printf("\nStage 2: Envelope...\n");
    float *env = envelope(I, Q, N);
    free(I); free(Q);
    if (!env) return 1;

    float emin = env[0], emax = env[0], esum = 0.0f;
    uint32_t k;
    for (k = 0; k < N; k++) {
        if (env[k] < emin) emin = env[k];
        if (env[k] > emax) emax = env[k];
        esum += env[k];
    }
    printf("  min=%.1f  max=%.1f  mean=%.2f\n", emin, emax, esum/N);

    /* Stage 3: Template */
    printf("\nStage 3: Template...\n");
    float tmpl[PREAMBLE_SAMP];
    float tmpl_norm = build_template(tmpl);
    printf("  ON indices (0-based): ");
    int i;
    for (i = 0; i < PREAMBLE_SAMP; i++)
        if (tmpl[i] > 0.5f) printf("%d ", i);
    printf("\n  Norm: %.4f\n", tmpl_norm);

    /* Stage 4: Detect */
    printf("\nStage 4: Detecting...\n");
    printf("  Threshold : %.2f\n", MF_THRESH);
    printf("  Min gap   : %d samples (%.1f us)\n",
           MIN_GAP_SAMP, MIN_GAP_SAMP / FS * 1e6);

    detection_t *dets = (detection_t*)malloc(MAX_PEAKS * sizeof(detection_t));
    if (!dets) return 1;

    int n_det = detect_preambles(env, N, tmpl, tmpl_norm, dets, MAX_PEAKS);
    free(env);

    printf("  Detections: %d\n", n_det);

    /* Results */
    printf("\n=======================================================\n");
    printf("  DETECTIONS\n");
    printf("=======================================================\n");
    printf("  %-5s  %-10s  %-14s  %s\n","No.","Sample","Time(us)","Score");
    printf("  %-5s  %-10s  %-14s  %s\n","---","------","---------","-----");

    int d;
    for (d = 0; d < n_det; d++)
        printf("  %-5d  %-10u  %-14.2f  %.4f\n",
               d+1, dets[d].k_peak, dets[d].time_us, dets[d].score);

    if (n_det > 1) {
        printf("\n  Inter-burst gaps:\n");
        for (d = 1; d < n_det; d++) {
            uint32_t gap = dets[d].k_peak - dets[d-1].k_peak;
            printf("  %d→%d : %u samples (%.2f us)\n",
                   d, d+1, gap, gap / FS * 1e6);
        }
    }
    printf("=======================================================\n");

    free(dets);
    return 0;
}
