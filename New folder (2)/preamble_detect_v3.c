/*
 * preamble_detect_v3.c
 * ADS-B Preamble Detection at 6.144 MHz
 * v3: Added energy block pre-filter matching MATLAB Stage 3.
 *
 * Compile: gcc -O2 -Wall -std=c99 -o preamble_detect preamble_detect_v3.c -lm
 * Run:     ./preamble_detect your_file.txt
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define FS                  6144000.0
#define FRAME_LEN           2050
#define HEADER_LEN          2
#define PAYLOAD_LEN         2048
#define PREAMBLE_SAMP       49
#define MIN_GAP_SAMP        737
#define MF_THRESH           0.40f
#define MAX_PEAKS           4096
#define BLOCK_SIZE          256
#define ENERGY_THRESH_FRAC  0.05f
#define BLOCK_GAP           8
#define MAX_WINDOWS         8192
#define MSG_SAMP_EXTRA      (112*6 + 49)

static const int PULSE_START[4] = { 0,  6, 21, 27 };
static const int PULSE_END[4]   = { 3,  9, 24, 30 };

typedef struct { uint32_t start; uint32_t end; } window_t;
typedef struct { uint32_t k_peak; float score; double time_us; } detection_t;

static float build_template(float *tmpl) {
    int p, i;
    memset(tmpl, 0, PREAMBLE_SAMP * sizeof(float));
    for (p=0; p<4; p++)
        for (i=PULSE_START[p]; i<PULSE_END[p] && i<PREAMBLE_SAMP; i++)
            tmpl[i] = 1.0f;
    float ns=0.0f;
    for (i=0; i<PREAMBLE_SAMP; i++) ns += tmpl[i]*tmpl[i];
    return sqrtf(ns);
}

static float mf_score_at(const float *env, uint32_t k, const float *tmpl, float tn) {
    float dot=0.0f, le=0.0f; int i;
    for (i=0; i<PREAMBLE_SAMP; i++) { float e=env[k+i]; dot+=e*tmpl[i]; le+=e*e; }
    float d = sqrtf(le)*tn;
    return (d<1e-10f)?0.0f:dot/d;
}

static uint32_t parse_file(const char *fn, float **Io, float **Qo) {
    FILE *fp = fopen(fn,"r");
    if (!fp) { fprintf(stderr,"Cannot open: %s\n",fn); return 0; }
    uint32_t total=0; char buf[64];
    while (fgets(buf,sizeof(buf),fp)) total++;
    rewind(fp);
    printf("  Total lines : %u\n", total);
    uint32_t *raw=(uint32_t*)malloc(total*sizeof(uint32_t));
    if (!raw){fclose(fp);return 0;}
    uint32_t k=0;
    while (k<total && fgets(buf,sizeof(buf),fp)) {
        char *p=buf; while(*p==' '||*p=='\t')p++;
        raw[k++]=(*p=='\0'||*p=='\n'||*p=='\r')?0u:(uint32_t)strtoul(p,NULL,16);
    }
    fclose(fp);
    uint32_t n_full=total/FRAME_LEN, leftover=total-n_full*FRAME_LEN;
    uint32_t n_partial=(leftover>HEADER_LEN)?leftover-HEADER_LEN:0;
    uint32_t n_total=n_full*PAYLOAD_LEN+n_partial;
    printf("  Full frames : %u\n", n_full);
    printf("  IQ samples  : %u  (%.2f ms)\n", n_total, n_total/FS*1000.0);
    float *I=(float*)malloc(n_total*sizeof(float));
    float *Q=(float*)malloc(n_total*sizeof(float));
    if (!I||!Q){free(raw);return 0;}
    uint32_t iq=0,li=0,f,j;
    for (f=0;f<n_full;f++) {
        li+=HEADER_LEN;
        for (j=0;j<PAYLOAD_LEN;j++) {
            uint32_t w=raw[li++]; int32_t qr=(int32_t)(w>>16),ir=(int32_t)(w&0xFFFF);
            if(qr>=32768)qr-=65536; if(ir>=32768)ir-=65536;
            I[iq]=(float)ir; Q[iq]=(float)qr; iq++;
        }
    }
    if (n_partial>0) {
        li+=HEADER_LEN;
        for (j=0;j<n_partial&&li<total;j++) {
            uint32_t w=raw[li++]; int32_t qr=(int32_t)(w>>16),ir=(int32_t)(w&0xFFFF);
            if(qr>=32768)qr-=65536; if(ir>=32768)ir-=65536;
            I[iq]=(float)ir; Q[iq]=(float)qr; iq++;
        }
    }
    free(raw);
    double si=0.0,sq=0.0;
    for (j=0;j<iq;j++){si+=I[j];sq+=Q[j];}
    float dci=(float)(si/iq),dcq=(float)(sq/iq);
    for (j=0;j<iq;j++){I[j]-=dci;Q[j]-=dcq;}
    *Io=I; *Qo=Q; return iq;
}

static float* make_envelope(const float *I, const float *Q, uint32_t N) {
    float *e=(float*)malloc(N*sizeof(float)); if(!e)return NULL;
    uint32_t k;
    for (k=0;k<N;k++) e[k]=sqrtf(I[k]*I[k]+Q[k]*Q[k]);
    return e;
}

static int energy_prefilter(const float *env, uint32_t N,
                             window_t *wins, int max_win) {
    uint32_t nb=N/BLOCK_SIZE; float emax=0.0f; uint32_t k;
    for (k=0;k<N;k++) if(env[k]>emax) emax=env[k];
    float floor_val=ENERGY_THRESH_FRAC*emax;
    printf("  Env max         : %.1f\n", emax);
    printf("  Energy floor    : %.1f  (%.0f%% of max)\n",
           floor_val, ENERGY_THRESH_FRAC*100.0f);

    uint8_t *det=(uint8_t*)calloc(nb,1); if(!det)return 0;
    uint32_t b; int ndb=0;
    for (b=0;b<nb;b++) {
        float s=0.0f; uint32_t si=b*BLOCK_SIZE;
        for (k=si;k<si+BLOCK_SIZE;k++) s+=env[k];
        if (s/BLOCK_SIZE > floor_val){det[b]=1;ndb++;}
    }
    printf("  Detected blocks : %d / %u\n", ndb, nb);
    if (ndb==0) {
        printf("  WARNING: 0 blocks. Scanning full signal.\n");
        wins[0].start=0; wins[0].end=N; free(det); return 1;
    }

    int nw=0; int in_seg=0; uint32_t seg_s=0,seg_e=0;
    for (b=0;b<nb;b++) {
        if (det[b]) {
            if (!in_seg){seg_s=b;seg_e=b;in_seg=1;}
            else seg_e=b;
        } else {
            if (in_seg && (b-seg_e)>(uint32_t)BLOCK_GAP) {
                uint32_t cs=seg_s*BLOCK_SIZE;
                uint32_t ce=seg_e*BLOCK_SIZE+BLOCK_SIZE+MSG_SAMP_EXTRA;
                if(ce>N)ce=N;
                if(nw<max_win){wins[nw].start=cs;wins[nw].end=ce;nw++;}
                in_seg=0;
            }
        }
    }
    if (in_seg) {
        uint32_t cs=seg_s*BLOCK_SIZE;
        uint32_t ce=seg_e*BLOCK_SIZE+BLOCK_SIZE+MSG_SAMP_EXTRA;
        if(ce>N)ce=N;
        if(nw<max_win){wins[nw].start=cs;wins[nw].end=ce;nw++;}
    }
    free(det);
    printf("  Candidate windows: %d\n", nw);
    return nw;
}

static int detect_preambles(const float *env, uint32_t N,
                             const window_t *wins, int nw,
                             const float *tmpl, float tn,
                             detection_t *dets, int max_dets) {
    int n_det=0; int32_t last_k=-(int32_t)MIN_GAP_SAMP; int wi;
    for (wi=0;wi<nw;wi++) {
        uint32_t cs=wins[wi].start;
        uint32_t ce=wins[wi].end;
        if (ce>N-PREAMBLE_SAMP-1) ce=N-PREAMBLE_SAMP-1;
        if (cs>=ce) continue;
        uint32_t k=cs;
        while (k<=ce) {
            float sc=mf_score_at(env,k,tmpl,tn);
            if (sc<MF_THRESH){k++;continue;}
            float best_sc=sc; uint32_t best_k=k,last_above=k;
            uint32_t kk=k+1;
            while (kk<=ce) {
                float sc2=mf_score_at(env,kk,tmpl,tn);
                if (sc2>=MF_THRESH){
                    if(sc2>best_sc){best_sc=sc2;best_k=kk;}
                    last_above=kk; kk++;
                } else {
                    if((kk-last_above)>10) break;
                    kk++;
                }
            }
            k=kk;
            if ((int32_t)best_k-last_k<(int32_t)MIN_GAP_SAMP) continue;
            if (n_det<max_dets){
                dets[n_det].k_peak=best_k;
                dets[n_det].score=best_sc;
                dets[n_det].time_us=(double)best_k/FS*1e6;
                n_det++;
            }
            last_k=(int32_t)best_k;
            if (k<best_k+MIN_GAP_SAMP) k=best_k+MIN_GAP_SAMP;
        }
    }
    return n_det;
}

int main(int argc, char *argv[]) {
    const char *fn=(argc>=2)?argv[1]:"adsb_data.txt";
    printf("=======================================================\n");
    printf("  ADS-B PREAMBLE DETECTION v3  |  Fs=6.144MHz\n");
    printf("  File: %s\n",fn);
    printf("=======================================================\n\n");

    printf("Stage 1: Parsing...\n");
    float *I=NULL,*Q=NULL;
    uint32_t N=parse_file(fn,&I,&Q);
    if (!N) return 1;

    printf("\nStage 2: Envelope...\n");
    float *env=make_envelope(I,Q,N);
    free(I);free(Q);
    if (!env) return 1;
    float emin=env[0],emax=env[0],esum=0.0f; uint32_t k;
    for(k=0;k<N;k++){if(env[k]<emin)emin=env[k];if(env[k]>emax)emax=env[k];esum+=env[k];}
    printf("  min=%.1f  max=%.1f  mean=%.2f\n",emin,emax,esum/N);

    printf("\nStage 3: Energy pre-filter...\n");
    window_t *wins=(window_t*)malloc(MAX_WINDOWS*sizeof(window_t));
    if (!wins) return 1;
    int nw=energy_prefilter(env,N,wins,MAX_WINDOWS);

    printf("\nStage 4: Template...\n");
    float tmpl[PREAMBLE_SAMP]; float tn=build_template(tmpl);
    printf("  ON indices (0-based): ");
    int i; for(i=0;i<PREAMBLE_SAMP;i++) if(tmpl[i]>0.5f) printf("%d ",i);
    printf("\n  Norm: %.4f\n",tn);

    printf("\nStage 5: Detecting...\n");
    printf("  MF threshold  : %.2f\n",MF_THRESH);
    printf("  Min gap       : %d samples (%.1f us)\n",
           MIN_GAP_SAMP,MIN_GAP_SAMP/FS*1e6);

    detection_t *dets=(detection_t*)malloc(MAX_PEAKS*sizeof(detection_t));
    if (!dets) return 1;
    int nd=detect_preambles(env,N,wins,nw,tmpl,tn,dets,MAX_PEAKS);
    free(env); free(wins);
    printf("  Detections    : %d\n",nd);

    printf("\n=======================================================\n");
    printf("  DETECTIONS\n");
    printf("=======================================================\n");
    printf("  %-5s  %-10s  %-14s  %s\n","No.","Sample","Time(us)","Score");
    printf("  %-5s  %-10s  %-14s  %s\n","---","------","---------","-----");
    int d;
    for(d=0;d<nd;d++)
        printf("  %-5d  %-10u  %-14.2f  %.4f\n",
               d+1,dets[d].k_peak,dets[d].time_us,dets[d].score);
    if (nd>1) {
        printf("\n  Inter-burst gaps:\n");
        for(d=1;d<nd;d++){
            uint32_t gap=dets[d].k_peak-dets[d-1].k_peak;
            printf("  %d->%d : %u samples (%.2f us)\n",d,d+1,gap,gap/FS*1e6);
        }
    }
    printf("=======================================================\n");
    free(dets); return 0;
}
