/*
 * preamble_detect.c
 * -----------------
 * ADS-B Preamble Detection at 6.144 MHz
 *
 * Input  : flat IQ array parsed from hex file
 *          Each 32-bit word: bits[31:16]=Q, bits[15:0]=I
 *
 * Output : array of peak sample indices where preamble was found
 *
 * Compile:
 *   gcc -O2 -o preamble_detect preamble_detect.c -lm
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
   CONSTANTS
   ============================================================ */
#define FS              6144000.0f      /* 6.144 MHz                  */
#define FRAME_LEN       2050            /* lines per frame             */
#define HEADER_LEN      2               /* header lines per frame      */
#define PAYLOAD_LEN     2048            /* IQ samples per frame        */

#define PREAMBLE_SAMP   49              /* 8us x 6.144MHz = 49 samples */
#define MIN_GAP_SAMP    737             /* ~120us minimum burst gap    */
#define MF_THRESH       0.40f           /* normalized score threshold  */
#define MAX_PEAKS       4096            /* max detections to store     */

/* ADS-B preamble pulse regions at 6.144 MHz
 * Pulse 1: 0.0–0.5 us  → samples 0–2   (floor(0.5e-6 * 6.144e6) = 3)
 * Pulse 2: 1.0–1.5 us  → samples 6–8
 * Pulse 3: 3.5–4.0 us  → samples 21–23
 * Pulse 4: 4.5–5.0 us  → samples 27–29
 * Total template length = 49 samples (8 us)
 */

/* ============================================================
   DATA TYPES
   ============================================================ */
typedef struct {
    uint32_t k_peak;       /* sample index of preamble start   */
    float    score;        /* normalized MF score 0.0 – 1.0   */
    double   time_us;      /* absolute time in microseconds    */
} detection_t;

/* ============================================================
   BUILD PREAMBLE TEMPLATE
   Sets tmpl[i] = 1.0 at pulse positions, 0.0 at gaps.
   Returns norm of template.
   ============================================================ */
static float build_template(float *tmpl)
{
    /* pulse boundaries in samples (start inclusive, end exclusive) */
    int pulse_start[4] = { 0,  6, 21, 27 };
    int pulse_end[4]   = { 3,  9, 24, 30 };
    int p, i;

    memset(tmpl, 0, PREAMBLE_SAMP * sizeof(float));

    for (p = 0; p < 4; p++) {
        for (i = pulse_start[p]; i < pulse_end[p]; i++) {
            if (i < PREAMBLE_SAMP)
                tmpl[i] = 1.0f;
        }
    }

    /* compute norm */
    float norm_sq = 0.0f;
    for (i = 0; i < PREAMBLE_SAMP; i++)
        norm_sq += tmpl[i] * tmpl[i];

    return sqrtf(norm_sq);
}

/* ============================================================
   NORMALIZED MATCHED FILTER SCORE
   Computes score at position k:
     dot  = sum(env[k..k+48] * tmpl[0..48])
     le   = sum(env[k..k+48]^2)
     score = dot / (sqrt(le) * tmpl_norm)
   ============================================================ */
static float mf_score_at(const float *env,
                          uint32_t     k,
                          const float *tmpl,
                          float        tmpl_norm)
{
    float dot = 0.0f;
    float le  = 0.0f;
    int   i;

    for (i = 0; i < PREAMBLE_SAMP; i++) {
        float e = env[k + i];
        dot += e * tmpl[i];
        le  += e * e;
    }

    float denom = sqrtf(le) * tmpl_norm;
    if (denom < 1e-10f) return 0.0f;
    return dot / denom;
}

/* ============================================================
   PARSE FILE AND EXTRACT FLAT IQ ARRAY
   Returns number of IQ samples extracted.
   Caller must free *I_out and *Q_out.
   ============================================================ */
static uint32_t parse_file(const char *filename,
                            float     **I_out,
                            float     **Q_out)
{
    FILE *fp = fopen(filename, "r");
    if (!fp) {
        fprintf(stderr, "ERROR: Cannot open %s\n", filename);
        return 0;
    }

    /* Count lines first */
    uint32_t total_lines = 0;
    {
        char buf[64];
        while (fgets(buf, sizeof(buf), fp)) total_lines++;
    }
    rewind(fp);

    fprintf(stdout, "  Total lines : %u\n", total_lines);

    /* Allocate raw hex values */
    uint32_t *raw = (uint32_t*)malloc(total_lines * sizeof(uint32_t));
    if (!raw) { fclose(fp); return 0; }

    /* Read all hex values */
    uint32_t k = 0;
    char buf[64];
    while (k < total_lines && fgets(buf, sizeof(buf), fp)) {
        /* strip whitespace */
        char *p = buf;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '\r') {
            raw[k++] = 0;
        } else {
            raw[k++] = (uint32_t)strtoul(p, NULL, 16);
        }
    }
    fclose(fp);

    /* Calculate IQ count */
    uint32_t n_full    = total_lines / FRAME_LEN;
    uint32_t leftover  = total_lines - n_full * FRAME_LEN;
    uint32_t n_partial = (leftover > HEADER_LEN) ? (leftover - HEADER_LEN) : 0;
    uint32_t n_total   = n_full * PAYLOAD_LEN + n_partial;

    fprintf(stdout, "  Full frames : %u\n", n_full);
    fprintf(stdout, "  IQ samples  : %u  (%.2f ms)\n",
            n_total, n_total / FS * 1000.0f);

    float *I = (float*)malloc(n_total * sizeof(float));
    float *Q = (float*)malloc(n_total * sizeof(float));
    if (!I || !Q) { free(raw); return 0; }

    uint32_t iq_idx   = 0;
    uint32_t line_idx = 0;
    uint32_t f, j;

    /* Full frames */
    for (f = 0; f < n_full; f++) {
        line_idx += HEADER_LEN;            /* skip header */
        for (j = 0; j < PAYLOAD_LEN; j++) {
            uint32_t word = raw[line_idx++];
            int32_t  q_raw = (int32_t)(word >> 16);
            int32_t  i_raw = (int32_t)(word & 0xFFFF);
            /* sign extend 16-bit */
            if (q_raw >= 32768) q_raw -= 65536;
            if (i_raw >= 32768) i_raw -= 65536;
            I[iq_idx] = (float)i_raw;
            Q[iq_idx] = (float)q_raw;
            iq_idx++;
        }
    }

    /* Partial last frame */
    if (n_partial > 0) {
        line_idx += HEADER_LEN;
        for (j = 0; j < n_partial && line_idx < total_lines; j++) {
            uint32_t word = raw[line_idx++];
            int32_t  q_raw = (int32_t)(word >> 16);
            int32_t  i_raw = (int32_t)(word & 0xFFFF);
            if (q_raw >= 32768) q_raw -= 65536;
            if (i_raw >= 32768) i_raw -= 65536;
            I[iq_idx] = (float)i_raw;
            Q[iq_idx] = (float)q_raw;
            iq_idx++;
        }
    }

    free(raw);

    /* DC removal */
    double sum_i = 0.0, sum_q = 0.0;
    for (j = 0; j < iq_idx; j++) {
        sum_i += I[j];
        sum_q += Q[j];
    }
    float dc_i = (float)(sum_i / iq_idx);
    float dc_q = (float)(sum_q / iq_idx);
    for (j = 0; j < iq_idx; j++) {
        I[j] -= dc_i;
        Q[j] -= dc_q;
    }

    *I_out = I;
    *Q_out = Q;
    return iq_idx;
}

/* ============================================================
   COMPUTE ENVELOPE
   env[k] = sqrt(I[k]^2 + Q[k]^2)
   ============================================================ */
static float* compute_envelope(const float *I,
                                const float *Q,
                                uint32_t     N)
{
    float *env = (float*)malloc(N * sizeof(float));
    if (!env) return NULL;

    uint32_t k;
    for (k = 0; k < N; k++)
        env[k] = sqrtf(I[k]*I[k] + Q[k]*Q[k]);

    return env;
}

/* ============================================================
   PREAMBLE DETECTION
   Scans envelope with normalized matched filter.
   Returns number of detections found.
   ============================================================ */
static int detect_preambles(const float  *env,
                             uint32_t      N,
                             const float  *tmpl,
                             float         tmpl_norm,
                             detection_t  *detections,
                             int           max_detections)
{
    int      n_det    = 0;
    int      last_peak= -(int)MIN_GAP_SAMP;
    uint32_t scan_end = N - PREAMBLE_SAMP - 1;
    uint32_t k;

    for (k = 0; k < scan_end; k++) {

        float sc = mf_score_at(env, k, tmpl, tmpl_norm);

        if (sc < MF_THRESH) continue;

        /* Found a crossing — find the peak in a small window */
        float    best_sc = sc;
        uint32_t best_k  = k;
        uint32_t kf;

        for (kf = k + 1;
             kf < scan_end && kf < k + PREAMBLE_SAMP;
             kf++)
        {
            float sc2 = mf_score_at(env, kf, tmpl, tmpl_norm);
            if (sc2 > best_sc) {
                best_sc = sc2;
                best_k  = kf;
            } else if (sc2 < MF_THRESH) {
                break;
            }
        }

        /* Enforce minimum gap between detections */
        if ((int)best_k - last_peak < (int)MIN_GAP_SAMP) {
            k = best_k;   /* skip ahead past this region */
            continue;
        }

        /* Store detection */
        if (n_det < max_detections) {
            detections[n_det].k_peak   = best_k;
            detections[n_det].score    = best_sc;
            detections[n_det].time_us  = (double)best_k / FS * 1e6;
            n_det++;
        }

        last_peak = (int)best_k;
        k = best_k + MIN_GAP_SAMP;   /* jump past minimum gap */
    }

    return n_det;
}

/* ============================================================
   MAIN
   ============================================================ */
int main(int argc, char *argv[])
{
    const char *filename = "adsb_data.txt";
    if (argc >= 2) filename = argv[1];

    printf("=======================================================\n");
    printf("  ADS-B PREAMBLE DETECTION  |  Fs=6.144MHz\n");
    printf("  File: %s\n", filename);
    printf("=======================================================\n\n");

    /* --- Stage 1: Parse file --- */
    printf("Stage 1: Parsing file...\n");
    float    *I = NULL, *Q = NULL;
    uint32_t  N = parse_file(filename, &I, &Q);
    if (N == 0) {
        fprintf(stderr, "Failed to parse file.\n");
        return 1;
    }

    /* --- Stage 2: Envelope --- */
    printf("\nStage 2: Computing envelope...\n");
    float *env = compute_envelope(I, Q, N);
    if (!env) {
        fprintf(stderr, "Out of memory.\n");
        return 1;
    }
    free(I);
    free(Q);

    /* Envelope stats */
    float env_min = env[0], env_max = env[0], env_sum = 0.0f;
    uint32_t k;
    for (k = 0; k < N; k++) {
        if (env[k] < env_min) env_min = env[k];
        if (env[k] > env_max) env_max = env[k];
        env_sum += env[k];
    }
    printf("  min=%.1f  max=%.1f  mean=%.2f\n",
           env_min, env_max, env_sum / N);

    /* --- Stage 3: Build preamble template --- */
    printf("\nStage 3: Building preamble template...\n");
    float tmpl[PREAMBLE_SAMP];
    float tmpl_norm = build_template(tmpl);

    printf("  Template (%d samples): ", PREAMBLE_SAMP);
    int i;
    for (i = 0; i < PREAMBLE_SAMP; i++) printf("%d", (int)tmpl[i]);
    printf("\n");
    printf("  Pulse ON indices: ");
    for (i = 0; i < PREAMBLE_SAMP; i++)
        if (tmpl[i] > 0.5f) printf("%d ", i);
    printf("\n");
    printf("  Template norm: %.4f\n", tmpl_norm);

    /* --- Stage 4: Preamble detection --- */
    printf("\nStage 4: Scanning for preambles...\n");
    printf("  MF threshold : %.2f\n", MF_THRESH);
    printf("  Min gap      : %d samples (%.1f us)\n",
           MIN_GAP_SAMP, MIN_GAP_SAMP / FS * 1e6f);

    detection_t *detections = (detection_t*)malloc(
                               MAX_PEAKS * sizeof(detection_t));
    if (!detections) {
        fprintf(stderr, "Out of memory.\n");
        return 1;
    }

    int n_det = detect_preambles(env, N, tmpl, tmpl_norm,
                                 detections, MAX_PEAKS);

    printf("  Detections   : %d\n\n", n_det);

    /* --- Print results --- */
    printf("=======================================================\n");
    printf("  PREAMBLE DETECTIONS\n");
    printf("=======================================================\n");
    printf("  %-6s  %-12s  %-12s  %s\n",
           "No.", "Sample", "Time (us)", "Score");
    printf("  %-6s  %-12s  %-12s  %s\n",
           "---", "------", "---------", "-----");

    int d;
    for (d = 0; d < n_det; d++) {
        printf("  %-6d  %-12u  %-12.2f  %.4f\n",
               d + 1,
               detections[d].k_peak,
               detections[d].time_us,
               detections[d].score);
    }

    if (n_det > 1) {
        printf("\n  Inter-burst gaps:\n");
        for (d = 1; d < n_det; d++) {
            uint32_t gap_samp = detections[d].k_peak -
                                detections[d-1].k_peak;
            double   gap_us   = (double)gap_samp / FS * 1e6;
            printf("  Burst %d → %d :  %u samples  (%.2f us)\n",
                   d, d+1, gap_samp, gap_us);
        }
    }

    printf("=======================================================\n\n");

    /* Cleanup */
    free(env);
    free(detections);
    return 0;
}
