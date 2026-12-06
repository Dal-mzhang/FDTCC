/*-----------------Fast double-difference cross-correlation (FDTCC)-----------
                           Min Liu & Miao Zhang
                       m.liu@dal.ca & miao.zhang@dal.ca
                             Dalhouise University         
                                 Nov. 15 2019		

# MiniSEED-only revision (2026): Miao Zhang, with assistance from Codex.
# Create dt.cc from daily or event-cut MiniSEED samples supplied in memory.
#
#  -------|-----------|------------------|------
#             (wb)   pick      (wa)
#
# For P phase CC, if your "wa" is larger than 0.9*(ts-tp), it will be replaced 
# by 0.9*(ts-tp) to make sure you don't include S phase.
# For S phase CC, if your "wb" is larger than 0.5*(ts-tp), it will be replaced
# by 0.5*(ts-tp) to make sure you don't include P phase.
---------------------------------------------------------------------------*/
#include "waveform.h"
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

// define name of ouput files
#define INPUT1 "Input.p"
#define INPUT2 "Input.s1"
#define INPUT3 "Input.s2"
#define OUTPUT "dt.cc"
#define SAC_BANDPASS "BP"
#define SAC_BUTTERWORTH "BU"

typedef struct picks {
    char sta[8];
    char phase[5];
    float arr1;
    float arr2;
    double ccv;
    float shift;
    int quality;
    float diff;
} PICK;
typedef struct event_pair {
    int event1;
    int event2;
    int index[2];
    PICK* pk;

} PAIR;

typedef struct stationinfo {
    float stlo;
    float stla;
    char net[5];
    char sta[8];
    char comp[4];
    float elev;
} STATION;

typedef struct eventinfo {
    char date[10];
    char time[10];
    double sec;
    float evlo;
    float evla;
    float evdp;
    int event;
    float* pSNR;
} EVENT;

typedef struct phases {
    char sta[10];
    char phase[5];
    float time;
} PHASE;

typedef struct phaseinfo {
    int count, capacity;
    PHASE* pa;
} PHASEINF;

typedef struct ttable {
    double gdist;
    double dep;
    double ptime;
    double stime;
    double prayp;
    double srayp;
    double phslow;
    double shslow;
    char pphase[10];
    char sphase[10];
} TTT;

// declaration of function
enum { EAST, NORTH, VERTICAL, S_COMPONENTS };
typedef struct {
    float *wave[S_COMPONENTS];
    double snr[S_COMPONENTS];
} SArrival;

static void SubccS(PAIR*, const SArrival*, const SArrival*, const int*, int, int, int);
void SubccP(PAIR*, float**, int*, int, int);
void Correct_Sshift(PAIR*, double*, char**, int*);
void Correct_Pshift(PAIR*, double*, char**, int*);
void Transfer_sec(EVENT*, int);
void Cal_tt(PAIR*, PAIR*, EVENT*, STATION*);

void ddistaz(double, double, double, double, double*);
static double component_snr(const float *wave, float before, float after);
void Replace(PAIR*, PHASEINF*, int, int);
void taper(float*, int, float, float);
void rtrend(float*, int);
static void prepare_bandpass(float *wave, int npts);
void xapiir(float*, int, char*, double, double, int, char*, double, double, double, int);

TTT* TB;
STATION* ST;
PAIR* PO;
PAIR* PT;
EVENT* EVE;
PHASEINF* PIN;

// globe parameters
int NP = 1700000;
int NS = 120;
int NE = 30000;
int np; // number of event pairs
int ns; // number of stations
int ne; // number of events
int ntb = 100000; // number of lines in ttt
float wb;
float wa;
float wf;
float wbs;
float was;
float wfs;
float delta = 0.01;
float threshold = 0.5;
float trx;
float tdx;
float tdh;
float trh;
float thre_SNR = 1.0;
float thre_shift = 1.5;
float timezone = 0 * 3600; //not tested

typedef struct {
    int id, index;
} EventIndex;

static int compare_ids(const void *a, const void *b)
{
    const EventIndex *left = a, *right = b;
    return (left->id > right->id) - (left->id < right->id);
}

static int event_index(const EventIndex *catalog, int id)
{
    EventIndex key = {id, 0};
    const EventIndex *found = bsearch(&key, catalog, ne, sizeof key, compare_ids);
    return found ? found->index : -1;
}

static int grid_columns, grid_rows;

static int configure_grid(int count)
{
    if (count <= 0 || !isfinite(tdx) || !isfinite(tdh))
        return 0;
    grid_columns = 1;
    while (grid_columns < count && TB[grid_columns].dep == TB[0].dep)
        grid_columns++;
    if (count % grid_columns != 0)
        return 0;
    grid_rows = count / grid_columns;
    for (int i = 0; i < count; i++) {
        double distance = TB[0].gdist + (i % grid_columns) * (double)tdx;
        double depth = TB[0].dep + (i / grid_columns) * (double)tdh;
        if (!isfinite(TB[i].gdist) || !isfinite(TB[i].dep) ||
            fabs(TB[i].gdist - distance) > 0.001 * tdx ||
            fabs(TB[i].dep - depth) > 0.001 * tdh)
            return 0;
    }
    return 1;
}

static int grid_index(double distance, double depth)
{
    /* Some REAL tables start one distance step from zero. Use the first
       node and its travel-time derivative for that near-source interval. */
    double last_distance = TB[grid_columns - 1].gdist;
    double last_depth = TB[(grid_rows - 1) * grid_columns].dep;
    if (!isfinite(distance) || !isfinite(depth) ||
        distance < fmax(0.0, TB[0].gdist - tdx) - 0.001 * tdx ||
        distance > last_distance + 0.001 * tdx ||
        depth < TB[0].dep - 0.001 * tdh || depth > last_depth + 0.001 * tdh) {
        fprintf(stderr, "Outside travel-time grid: distance %.5f degrees, depth %.3f km\n",
                distance, depth);
        exit(EXIT_FAILURE);
    }
    int col = (int)lround(fmax(0.0, (distance - TB[0].gdist) / tdx));
    int row = (int)lround((depth - TB[0].dep) / tdh);
    return row * grid_columns + col;
}

static float *read_arrival(const char *path, double pick, float before, float after,
                           float low, float high, double *snr)
{
    *snr = -1;
    WaveHeader hd;
    float *wave = read_waveform(path, &hd, pick - before - 1, pick + after + 1);
    if (!wave)
        return NULL;
    /* Largest possible sample index is in the full correlation window. */
    int last = (int)(1 / delta) + (int)((before + after) / delta - 0.5);
    if (fabs(hd.delta - delta) > 1e-5 * delta || hd.npts <= last || hd.npts < 2) {
        fprintf(stderr, "Skipping %s: incompatible sample interval or too few samples\n", path);
        free(wave);
        return NULL;
    }
    /* The input adapter marks internal MiniSEED gaps with NaN. Require
       continuous data throughout the cut, including the filter padding. */
    for (int i = 0; i < hd.npts; i++) {
        if (!isfinite(wave[i])) {
            free(wave);
            return NULL;
        }
    }
    if (low > 0 && high > 0) {
        prepare_bandpass(wave, hd.npts);
        size_t bytes = sizeof(*wave) * hd.npts;
        float *snr_wave = malloc(bytes);
        if (!snr_wave) {
            perror("Allocating SNR waveform");
            exit(EXIT_FAILURE);
        }
        memcpy(snr_wave, wave, bytes);
        /* The forward-only filter avoids backward ringing in the pre-pick noise. */
        xapiir(snr_wave, hd.npts, SAC_BUTTERWORTH, 0, 0, 2, SAC_BANDPASS, low, high, hd.delta, 1);
        *snr = component_snr(snr_wave, before, after);
        free(snr_wave);
        xapiir(wave, hd.npts, SAC_BUTTERWORTH, 0, 0, 4, SAC_BANDPASS, low, high, hd.delta, 2);
    } else {
        *snr = component_snr(wave, before, after);
    }
    return wave;
}

int fdtcc_main(int argc, char** argv)
{
    FILE *fp1, *fp2, *fp3;
    int i, j, error = 0;
    float low = -1, high = -1;
    char lines[500], flag[10];
    char staDir[100], tttDir[100], wavDir[100], eveDir[100], dctDir[100],
        paDir[100];
    float jk, jk1, jk2, jk3;
    int ID_event;
    int k = 0;
    int f = -3;
    char **staP, **staS1, **staS2;
    double *ptriger, *s1triger, *s2triger;
    float **waveP;
    SArrival *s_arrivals;
    int *labelP, *labelS1, *labelS2, *markP;
    double memory_require;
    char **la_staP, **la_staS1, **la_staS2;
    int size, npp, nss;
    int ife = 0, ifd = 0, ifp = 0;
    extern int np, ne, ns, ntb;
    extern float threshold, delta, trx, tdx, trh, tdh, wa, wb, wf, was, wbs, wfs;

    // read parametets
    for (i = 1; !error && i < argc; i++) {
        if (argv[i][0] == '-') {
            switch (argv[i][1]) {
            case 'C':
                error = sscanf(&argv[i][2], "%d/%d/%d", &ife, &ifd, &ifp) != 3;
                break;
            case 'W':
                sscanf(&argv[i][2], "%f/%f/%f/%f/%f/%f", &wb, &wa, &wf, &wbs, &was,
                    &wfs);
                break;
            case 'D':
                sscanf(&argv[i][2], "%f/%f/%f/%f", &delta, &threshold, &thre_SNR,
                    &thre_shift);
                break;
            case 'G':
                sscanf(&argv[i][2], "%f/%f/%f/%f", &trx, &trh, &tdx, &tdh);
                break;
            case 'B':
                sscanf(&argv[i][2], "%f/%f", &low, &high);
                break;
            case 'F':
                sscanf(&argv[i][2], "%d", &f);
                break;
            default:
                error = 1;
                break;
            }
        }
    }

    if (argc < 10 || (ife && argc < 11) || (ifd && argc < 12) ||
        (ifp && argc < 13) || error || !(delta > 0) || !isfinite(delta) ||
        !(tdx > 0) || !(tdh > 0) || !(wb >= 0 && wa >= 0 && wbs >= 0 && was >= 0 && wf >= 0 && wfs >= 0)) {
        fprintf(stderr, "Usage:  Fast double-difference cross-correlation (FDTCC) \n");
        fprintf(stderr, "        Create the dt.cc file for hypoDD, tomoDD, Growclust, etc.");
        fprintf(stderr, "(Authors: Min Liu & Miao Zhang)\n");
        fprintf(stderr,
            "	FDTCC -C(ife/ifd/ifp) -W(wb/wa/wf/wbs/was/wfs) "
            "-D(delta/threshold/thre_SNR/thre_shift)\n"
            "        -G(trx/trh/tdx/tdh) -B(low/high) -F(f)\n");
        fprintf(stderr, "                   "
                        "-------------------explanation------------------\n");
        fprintf(stderr, "	-C: specify the path of event.sel, dt.ct and "
                        "phase.dat (1: yes, 0: default names)\n");
        fprintf(stderr, "	-W: waveform window length before and after "
                        "picks and their maximum shift length\n");
        fprintf(stderr, "	-D: sampling interval, CC threshold, SNR threshold, max arrival time diff of the pick pair\n");
        fprintf(stderr, "	-G: ranges and grids in horizontal direction and depth (in traveltime table)\n");
        fprintf(stderr, "	-F: input data format (0: continuous data; 1: event segments)\n");
        fprintf(stderr, "	-B: waveform bandpass filtering (e.g., 2/8; "
                        "-1/-1: no filter applied).\n");
        fprintf(stderr, "         SAC name format: date/net.sta.comp, e.g., 20210101/AA.BBBB.HHZ\n"
                        "                           or eventID/net.sta.comop, e.g., 8/AA.BBBB.HHZ).\n");
        exit(-1);
    }
    strcpy(staDir, argv[7]);
    strcpy(tttDir, argv[8]);
    strcpy(wavDir, argv[9]);
    if (ife == 1)
        strcpy(eveDir, argv[10]);
    else
        strcpy(eveDir, "./event.sel");
    if (ifd == 1)
        strcpy(dctDir, argv[11]);
    else
        strcpy(dctDir, "./dt.ct");
    if (ifp == 1)
        strcpy(paDir, argv[12]);
    else
        strcpy(paDir, "./phase.dat");
    // read observed event pairs (dt.ct)
    PO = (PAIR*)malloc(sizeof(PAIR) * (NP));
    if ((fp1 = fopen(dctDir, "r")) == NULL) {
        fprintf(stderr, "Unable to open dt.ct\n");
        exit(-1);
    }
    j = 0;
    k = 0;
    while (fgets(lines, sizeof lines, fp1) != NULL) {
        if (sscanf(lines, "%9s", flag) != 1)
            continue;
        if (strcmp(flag, "#") == 0) {
            if (k >= NP || sscanf(lines, "%*s %d %d", &PO[k].event1, &PO[k].event2) != 2) {
                fprintf(stderr, "Invalid or excess pair in dt.ct\n");
                return EXIT_FAILURE;
            }
            k++;
        } else {
            /* Pair headers select the events. Observed times come from phase.dat. */
            char station[10], phase[5];
            float arrival1, arrival2, weight;
            if (k == 0 || sscanf(lines, "%9s %f %f %f %4s", station, &arrival1,
                                 &arrival2, &weight, phase) != 5) {
                fprintf(stderr, "Invalid observation in dt.ct\n");
                return EXIT_FAILURE;
            }
        }
    }
    fclose(fp1);
    np = k;
    printf("	FDTCC reads %d event-pairs\n", np);
    // read stations (REAL format)
    if ((fp1 = fopen(staDir, "r")) == NULL) {
        fprintf(stderr, "Unable to open stations\n");
        exit(-1);
    }
    ST = (STATION*)malloc(sizeof(STATION) * NS);
    k = 0;
    while (fgets(lines, 100, fp1) != NULL) {
        if (k >= NS || sscanf(lines, "%f %f %4s %7s %3s %f", &ST[k].stlo, &ST[k].stla, ST[k].net,
            ST[k].sta, ST[k].comp, &ST[k].elev) != 6) {
            fprintf(stderr, "Invalid or excess station in station file\n");
            return EXIT_FAILURE;
        }
        k++;
        if (k > NS) {
            fprintf(stderr, "Number of stations exceeds the preset NS, please "
                            "recompile with a larger NS!\n");
            exit(-1);
        }
    }
    ns = k;
    fclose(fp1);
    printf("	FDTCC reads %d stations\n", k);
    // read event information (event.sel)
    if ((fp1 = fopen(eveDir, "r")) == NULL) {
        fprintf(stderr, "Unable to open event.sel\n");
        exit(-1);
    }
    EVE = (EVENT*)malloc(sizeof(EVENT) * NE);

    k = 0;
    while (fgets(lines, 100, fp1) != NULL) {
        if (k >= NE || sscanf(lines, "%9s %9s %f %f %f %f %f %f %f %d", EVE[k].date, EVE[k].time,
            &EVE[k].evla, &EVE[k].evlo, &EVE[k].evdp, &jk, &jk1, &jk2, &jk3,
            &EVE[k].event) != 10) {
            fprintf(stderr, "Invalid or excess event in catalog\n");
            return EXIT_FAILURE;
        }
        if (EVE[k].evdp > trh) {
            fprintf(stderr, "event out of the travel-time table, please update it\n");
            fprintf(stderr,
                "	maximum distance and depth are %f and %f, respectively\n", trx,
                trh);
            exit(-1);
        }
        k++;
        if (k > NE) {
            fprintf(stderr, "Number of events exceeds the preset NE, please "
                            "recompile with a larger NE!\n");
            exit(-1);
        }
    }
    ne = k;
    for (i = 0; i < ne; i++) {
        EVE[i].pSNR = malloc(ns * sizeof(float));
    }
    printf("	FDTCC reads %d events\n", k);
    Transfer_sec(EVE, ne);
    fclose(fp1);
    fp1 = NULL;
    EventIndex *catalog = calloc(ne, sizeof *catalog);
    PIN = calloc(ne, sizeof *PIN);
    if (ne && (!catalog || !PIN))
        goto catalog_error;
    for (i = 0; i < ne; i++)
        catalog[i] = (EventIndex){EVE[i].event, i};
    qsort(catalog, ne, sizeof *catalog, compare_ids);
    for (i = 1; i < ne; i++) {
        if (catalog[i].id == catalog[i - 1].id) {
            fprintf(stderr, "Duplicate catalog event ID %d\n", catalog[i].id);
            goto catalog_error;
        }
    }
    for (i = 0; i < np; i++) {
        PO[i].index[0] = event_index(catalog, PO[i].event1);
        PO[i].index[1] = event_index(catalog, PO[i].event2);
        if (PO[i].index[0] < 0 || PO[i].index[1] < 0) {
            fprintf(stderr, "Pair %d %d refers to an event missing from event.sel\n",
                    PO[i].event1, PO[i].event2);
            goto catalog_error;
        }
    }
    fp1 = fopen(paDir, "r");
    if (!fp1) {
        perror(paDir);
        goto catalog_error;
    }
    int index = -1;
    while (fgets(lines, sizeof lines, fp1)) {
        if (sscanf(lines, "%9s", flag) != 1)
            continue;
        if (strcmp(flag, "#") == 0) {
            if (sscanf(lines, "%*s %*f %*f %*f %*f %*f %*f %*f %*f %*f %*f %*f %*f %*f %d", &ID_event) != 1) {
                fprintf(stderr, "Invalid phase header in %s\n", paDir);
                goto catalog_error;
            }
            index = event_index(catalog, ID_event);
        } else if (index >= 0) {
            PHASEINF *picks = &PIN[index];
            if (picks->count == picks->capacity) {
                int capacity = picks->capacity ? 2 * picks->capacity : 16;
                PHASE *items = realloc(picks->pa, capacity * sizeof *items);
                if (!items)
                    goto catalog_error;
                picks->pa = items;
                picks->capacity = capacity;
            }
            PHASE *pick = &picks->pa[picks->count];
            if (sscanf(lines, "%9s %f %*f %4s", pick->sta, &pick->time, pick->phase) != 3) {
                fprintf(stderr, "Invalid pick for event %d\n", ID_event);
                goto catalog_error;
            }
            picks->count++;
        }
    }
    fclose(fp1);
    free(catalog);
    // read tt table (REAL format)
    if ((fp1 = fopen(tttDir, "r")) == NULL) {
        fprintf(stderr, "Unable to open tttDir\n");
        exit(-1);
    }
    TB = (TTT*)malloc(sizeof(TTT) * ntb);
    k = 0;
    while (fgets(lines, 300, fp1) != NULL) {
        if (k >= ntb || sscanf(lines, "%lf %lf %lf %lf %lf %lf %lf %lf %9s %9s", &TB[k].gdist,
            &TB[k].dep, &TB[k].ptime, &TB[k].stime, &TB[k].prayp, &TB[k].srayp,
            &TB[k].phslow, &TB[k].shslow, TB[k].pphase, TB[k].sphase) != 10) {
            fprintf(stderr, "Invalid or excess travel-time table row\n");
            return EXIT_FAILURE;
        }
        if (!isfinite(TB[k].ptime) || !isfinite(TB[k].stime) ||
            !isfinite(TB[k].prayp) || !isfinite(TB[k].srayp) ||
            !isfinite(TB[k].phslow) || !isfinite(TB[k].shslow)) {
            fprintf(stderr, "Nonfinite travel-time table value\n");
            return EXIT_FAILURE;
        }
        k++;
        if (k > ntb) {
            fprintf(stderr, "Line of travel-time exceeds the preset ntb, please "
                            "recompile with a larger ntb!\n");
            exit(-1);
        }
    }
    fclose(fp1);
    if (!configure_grid(k)) {
        fprintf(stderr, "Invalid travel-time grid or spacing does not match -G\n");
        return EXIT_FAILURE;
    }
    printf("	FDTCC reads %d travel-times\n", k);

    // memory check
    npp = (int)(((wa + wb + 2)) / delta + 1);
    nss = (int)(((was + wbs + 2)) / delta + 1);
    size = ne * ns;
    memory_require = (size / (1024.0 * 1024.0 * 1024.0)) * (npp + 2.0 * nss) * sizeof(float);
    printf("	Memory require > %.2lf GB.\n", memory_require);

    // creat event pairs with theoretical travel times
    printf("	Creating database... \n");
    PT = (PAIR*)malloc(sizeof(PAIR) * np);
    for (i = 0; i < np; i++) {
        PT[i].pk = (PICK*)malloc(sizeof(PICK) * (ns * 2));
    }
    Cal_tt(PO, PT, EVE, ST);
    // update PT based on PO
#pragma omp parallel for shared(PT, PIN, np, ns) private(i, j)
    for (i = 0; i < np; i++) {
        for (j = 0; j < 2 * ns; j++) {
            Replace(PT, PIN, i, j);
        }
    }
#pragma omp barrier
    // read wavefrom
    fp1 = fopen(INPUT1, "w");
    fp2 = fopen(INPUT2, "w");
    fp3 = fopen(INPUT3, "w");
    if (fp1 == NULL || fp2 == NULL || fp3 == NULL) {
        fprintf(stderr, "Can't open INPUT files\n");
        exit(-1);
    }
    for (i = 0; i < ne; i++) {
        for (j = 0; j < ns; j++) {
            if (f == 0) {
                fprintf(fp1, "%s/%s/%s.%s.%c%cZ  %s      %.2lf   %d\n", wavDir,
                    EVE[i].date, ST[j].net, ST[j].sta, ST[j].comp[0], ST[j].comp[1],
                    ST[j].sta, EVE[i].sec, EVE[i].event);
                fprintf(fp2, "%s/%s/%s.%s.%c%cE  %s      %.2lf   %d\n", wavDir,
                    EVE[i].date, ST[j].net, ST[j].sta, ST[j].comp[0], ST[j].comp[1],
                    ST[j].sta, EVE[i].sec, EVE[i].event);
                fprintf(fp3, "%s/%s/%s.%s.%c%cN  %s     %.2lf   %d\n", wavDir,
                    EVE[i].date, ST[j].net, ST[j].sta, ST[j].comp[0], ST[j].comp[1],
                    ST[j].sta, EVE[i].sec, EVE[i].event);
            } else if (f == 1) {
                fprintf(fp1, "%s/%d/%s.%s.%c%cZ  %s     0.0   %d\n", wavDir,
                    EVE[i].event, ST[j].net, ST[j].sta, ST[j].comp[0], ST[j].comp[1],
                    ST[j].sta, EVE[i].event);
                fprintf(fp2, "%s/%d/%s.%s.%c%cE  %s     0.0   %d\n", wavDir,
                    EVE[i].event, ST[j].net, ST[j].sta, ST[j].comp[0], ST[j].comp[1],
                    ST[j].sta, EVE[i].event);
                fprintf(fp3, "%s/%d/%s.%s.%c%cN  %s     0.0   %d\n", wavDir,
                    EVE[i].event, ST[j].net, ST[j].sta, ST[j].comp[0], ST[j].comp[1],
                    ST[j].sta, EVE[i].event);
            }
        }
    }
    fclose(fp1);
    fclose(fp2);
    fclose(fp3);
    ptriger = (double*)malloc(ne * ns * sizeof(double));
    s1triger = (double*)malloc(ne * ns * sizeof(double));
    s2triger = (double*)malloc(ne * ns * sizeof(double));
    staP = (char**)malloc(sizeof(char*) * ne * ns);
    staS1 = (char**)malloc(sizeof(char*) * ne * ns);
    staS2 = (char**)malloc(sizeof(char*) * ne * ns);
    la_staP = (char**)malloc(sizeof(char*) * ne * ns);
    la_staS1 = (char**)malloc(sizeof(char*) * ne * ns);
    la_staS2 = (char**)malloc(sizeof(char*) * ne * ns);
    for (i = 0; i < ne * ns; i++) {
        staP[i] = (char*)malloc(sizeof(char) * 256);
        staS1[i] = (char*)malloc(sizeof(char) * 256);
        staS2[i] = (char*)malloc(sizeof(char) * 256);
        la_staP[i] = (char*)malloc(sizeof(char) * 10);
        la_staS1[i] = (char*)malloc(sizeof(char) * 10);
        la_staS2[i] = (char*)malloc(sizeof(char) * 10);
    }
    waveP = (float**)calloc(ne * ns, sizeof(float*));
    s_arrivals = calloc(size, sizeof(*s_arrivals));
    unsigned char *needs_vertical = calloc(size, sizeof(*needs_vertical));
    labelP = (int*)malloc(ne * ns * sizeof(int));
    labelS1 = (int*)malloc(ne * ns * sizeof(int));
    labelS2 = (int*)malloc(ne * ns * sizeof(int));
    markP = (int*)malloc(ne * ns * sizeof(int));
    fp1 = fopen(INPUT1, "r");
    fp2 = fopen(INPUT2, "r");
    fp3 = fopen(INPUT3, "r");
    if (fp1 == NULL || fp2 == NULL || fp3 == NULL) {
        fprintf(stderr, "Can't open INPUT files\n");
        exit(-1);
    }
    for (i = 0; i < ne * ns; i++) {
        fscanf(fp1, "%255s %9s %lf %d", staP[i], la_staP[i], &ptriger[i], &labelP[i]);
        fscanf(fp2, "%255s %9s %lf %d", staS1[i], la_staS1[i], &s1triger[i],
            &labelS1[i]);
        fscanf(fp3, "%255s %9s %lf %d", staS2[i], la_staS2[i], &s2triger[i],
            &labelS2[i]);
    }
    Correct_Pshift(PT, ptriger, la_staP, labelP);
    Correct_Sshift(PT, s1triger, la_staS1, labelS1);
    Correct_Sshift(PT, s2triger, la_staS2, labelS2);
#pragma omp parallel for
    for (i = 0; i < ne * ns; i++) {
        double p_snr;
        waveP[i] = read_arrival(staP[i], ptriger[i] - timezone, wb, wa, low, high, &p_snr);
        EVE[i / ns].pSNR[i % ns] = (float)p_snr;
        s_arrivals[i].wave[EAST] = read_arrival(staS1[i], s1triger[i] - timezone,
                                               wbs, was, low, high, &s_arrivals[i].snr[EAST]);
        s_arrivals[i].wave[NORTH] = read_arrival(staS2[i], s2triger[i] - timezone,
                                                wbs, was, low, high, &s_arrivals[i].snr[NORTH]);
        markP[i] = p_snr >= 0;
    }
#pragma omp barrier
    /* Read Z at the S pick only for pairs without a common horizontal. */
    for (i = 0; i < np; i++) {
        for (j = 0; j < ns; j++) {
            int a = PT[i].index[0] * ns + j, b = PT[i].index[1] * ns + j;
            if (!(s_arrivals[a].wave[EAST] && s_arrivals[b].wave[EAST]) &&
                !(s_arrivals[a].wave[NORTH] && s_arrivals[b].wave[NORTH]))
                needs_vertical[a] = needs_vertical[b] = 1;
        }
    }
#pragma omp parallel for
    for (i = 0; i < size; i++) {
        if (needs_vertical[i])
            s_arrivals[i].wave[VERTICAL] = read_arrival(staP[i], s1triger[i] - timezone,
                                                       wbs, was, low, high, &s_arrivals[i].snr[VERTICAL]);
    }
    free(needs_vertical);
    fclose(fp1);
    fclose(fp2);
    fclose(fp3);
    // calculate cc
    printf("	FDTCC starts to calculate ccv\n");
#pragma omp parallel for shared(PT, EVE, waveP) private(i, j)
    for (i = 0; i < np; i++) {
        int *pair_point = PT[i].index;
        for (j = 0; j < ns; j++) {
            if (markP[pair_point[0] * ns + j] == 0 || markP[pair_point[1] * ns + j] == 0 || EVE[pair_point[0]].pSNR[j] <= thre_SNR || EVE[pair_point[1]].pSNR[j] <= thre_SNR) {
                PT[i].pk[2 * j].quality = 0;
                continue;
            }
            PT[i].pk[2 * j].quality = 1;
            SubccP(PT, waveP, pair_point, i, j);
        }
    }
#pragma omp barrier
#pragma omp parallel for private(i, j)
    for (i = 0; i < np; i++) {
        for (j = 0; j < ns; j++) {
            const SArrival *a = &s_arrivals[PT[i].index[0] * ns + j];
            const SArrival *b = &s_arrivals[PT[i].index[1] * ns + j];
            int components[2], count = 0;
            if (a->wave[EAST] && b->wave[EAST])
                components[count++] = EAST;
            if (a->wave[NORTH] && b->wave[NORTH])
                components[count++] = NORTH;
            if (count == 0 && a->wave[VERTICAL] && b->wave[VERTICAL])
                components[count++] = VERTICAL;

            double snr_a = 0, snr_b = 0;
            int valid = count > 0;
            for (int k = 0; k < count; k++) {
                int c = components[k];
                if (a->snr[c] < 0 || b->snr[c] < 0) {
                    valid = 0;
                    break;
                }
                snr_a += a->snr[c];
                snr_b += b->snr[c];
            }
            PT[i].pk[2 * j + 1].quality = 0;
            if (valid && (float)(snr_a / count) > thre_SNR &&
                         (float)(snr_b / count) > thre_SNR) {
                PT[i].pk[2 * j + 1].quality = 1;
                SubccS(PT, a, b, components, count, i, j);
            }
        }
    }
#pragma omp barrier
    // output dt.cc
    fp1 = fopen(OUTPUT, "w");
    for (i = 0; i < np; i++) {
        fprintf(fp1, "#	%d	%d	0\n", PT[i].event1, PT[i].event2);
        for (j = 0; j < 2 * ns; j++) {
            if (PT[i].pk[j].quality == 1 && PT[i].pk[j].ccv >= threshold && PT[i].pk[j].ccv > 0) {
                fprintf(fp1, "%5s %10.4f %10.2lf %3s\n", PT[i].pk[j].sta,
                    PT[i].pk[j].arr1 - PT[i].pk[j].arr2 + PT[i].pk[j].shift,
                    PT[i].pk[j].ccv, PT[i].pk[j].phase);
            }
        }
    }
    fclose(fp1);
    printf("	Results were written in dt.cc\n");
    // free memory
    for (i = 0; i < np; i++) {
        free(PT[i].pk);
    }
    free(PT);
    free(PO);
    free(ST);
    for (i = 0; i < ne; i++) {
        free(EVE[i].pSNR);
    }
    free(EVE);
    free(TB);
    for (i = 0; i < ne * ns; i++) {
        free(staP[i]);
        free(staS1[i]);
        free(staS2[i]);
        free(waveP[i]);
        for (int c = 0; c < S_COMPONENTS; c++)
            free(s_arrivals[i].wave[c]);
        free(la_staP[i]);
        free(la_staS1[i]);
        free(la_staS2[i]);
    }
    free(la_staP);
    free(la_staS1);
    free(la_staS2);
    free(staP);
    free(staS1);
    free(staS2);
    free(markP);
    free(waveP);
    free(s_arrivals);
    free(ptriger);
    free(s1triger);
    free(s2triger);
    free(labelP);
    free(labelS1);
    free(labelS2);
    for (i = 0; i < ne; i++) {
        free(PIN[i].pa);
    }
    free(PIN);
    return EXIT_SUCCESS;

catalog_error:
    if (fp1)
        fclose(fp1);
    free(catalog);
    if (PIN) {
        for (i = 0; i < ne; i++)
            free(PIN[i].pa);
        free(PIN);
    }
    for (i = 0; i < ne; i++) {
        free(EVE[i].pSNR);
    }
    free(EVE);
    free(PO);
    free(ST);
    return EXIT_FAILURE;
}

// transfer hms to sec
void Transfer_sec(EVENT* EVE, int ne)
{
    int i;
    int h, m, s, ms;
    for (i = 0; i < ne; i++) {
        switch (strlen(EVE[i].time)) {
        case 1:
            sscanf(EVE[i].time, "%1d", &ms);
            EVE[i].sec = ((double)((ms))) / 100.0;
            break;
        case 2:
            sscanf(EVE[i].time, "%2d", &ms);
            EVE[i].sec = ((double)(ms)) / 100.0;
            break;
        case 3:
            sscanf(EVE[i].time, "%1d%2d", &s, &ms);
            EVE[i].sec = ((double)((s)*100 + ms)) / 100.0;
            break;
        case 4:
            sscanf(EVE[i].time, "%2d%2d", &s, &ms);
            EVE[i].sec = ((double)((s)*100 + ms)) / 100;
            break;
        case 5:
            sscanf(EVE[i].time, "%1d%2d%2d", &m, &s, &ms);
            EVE[i].sec = ((double)((m * 60 + s) * 100 + ms)) / 100;
            break;
        case 6:
            sscanf(EVE[i].time, "%2d%2d%2d", &m, &s, &ms);
            EVE[i].sec = ((double)((m * 60 + s) * 100 + ms)) / 100;
            break;
        case 7:
            sscanf(EVE[i].time, "%1d%2d%2d%2d", &h, &m, &s, &ms);
            EVE[i].sec = ((double)((h * 3600 + m * 60 + s) * 100 + ms)) / 100;
            break;
        case 8:
            sscanf(EVE[i].time, "%2d%2d%2d%2d", &h, &m, &s, &ms);
            EVE[i].sec = ((double)((h * 3600 + m * 60 + s) * 100 + ms)) / 100;
            break;
        default:
            printf("Wrong time point\n");
            break;
        }
    }
}

void Cal_tt(PAIR* PO, PAIR* PT, EVENT* EVE, STATION* ST)
{
    int i, j, ig, k;
    extern float trx, tdx, tdh;
    extern int np, ns;
    extern TTT* TB;
    double GCarc1, GCarc2;
    #pragma omp parallel for shared(PO, PT, EVE, ST, TB, np, ns, trx, tdx, tdh) private(i, j, ig, k, GCarc1, GCarc2)
    for (i = 0; i < np; i++) {
        int *event = PO[i].index;
        memcpy(PT[i].index, event, sizeof PT[i].index);
        PT[i].event1 = PO[i].event1;
        PT[i].event2 = PO[i].event2;
        k = 0;
        for (j = 0; j < ns; j++) {
            strcpy(PT[i].pk[k].sta, ST[j].sta);
            strcpy(PT[i].pk[k + 1].sta, ST[j].sta);
            strcpy(PT[i].pk[k].phase, "P");
            strcpy(PT[i].pk[k + 1].phase, "S");
            ddistaz(ST[j].stla, ST[j].stlo, EVE[event[0]].evla, EVE[event[0]].evlo, &GCarc1);
            ig = grid_index(GCarc1, EVE[event[0]].evdp);
	    PT[i].pk[k].arr1 = TB[ig].ptime + (GCarc1 - TB[ig].gdist) * TB[ig].prayp + (EVE[event[0]].evdp - TB[ig].dep) * TB[ig].phslow;
            PT[i].pk[k + 1].arr1 = TB[ig].stime + (GCarc1 - TB[ig].gdist) * TB[ig].srayp + (EVE[event[0]].evdp - TB[ig].dep) * TB[ig].shslow;
            ddistaz(ST[j].stla, ST[j].stlo, EVE[event[1]].evla, EVE[event[1]].evlo, &GCarc2);
            ig = grid_index(GCarc2, EVE[event[1]].evdp);
            PT[i].pk[k].arr2 = TB[ig].ptime + (GCarc2 - TB[ig].gdist) * TB[ig].prayp + (EVE[event[1]].evdp - TB[ig].dep) * TB[ig].phslow;
            PT[i].pk[k + 1].arr2 = TB[ig].stime + (GCarc2 - TB[ig].gdist) * TB[ig].srayp + (EVE[event[1]].evdp - TB[ig].dep) * TB[ig].shslow;
            PT[i].pk[k].diff = PT[i].pk[k].arr2 - PT[i].pk[k].arr1;
            PT[i].pk[k + 1].diff = PT[i].pk[k + 1].arr2 - PT[i].pk[k + 1].arr1;
	    k = k + 2;
        }
    }
    #pragma omp barrier
}

/* * Modified by M. Zhang
c Subroutine to calculate the Great Circle Arc distance
c    between two sets of geographic coordinates
c
c Given:  stalat => Latitude of first point (+N, -S) in degrees
c         stalon => Longitude of first point (+E, -W) in degrees
c         evtlat => Latitude of second point
c         evtlon => Longitude of second point
c
c Returns:  delta => Great Circle Arc distance in degrees
c           az    => Azimuth from pt. 1 to pt. 2 in degrees
c           baz   => Back Azimuth from pt. 2 to pt. 1 in degrees
c
c If you are calculating station-epicenter pairs, pt. 1 is the station
c
c Equations take from Bullen, pages 154, 155
c
c T. Owens, September 19, 1991
c           Sept. 25 -- fixed az and baz calculations
c
  P. Crotwell, Setember 27, 1994
            Converted to c to fix annoying problem of fortran giving wrong
               answers if the input doesn't contain a decimal point.
*/
void ddistaz(double stalat, double stalon, double evtlat, double evtlon,
    double* delta)
{
    // double stalat, stalon, evtlat, evtlon;
    // double delta, az, baz;
    double scolat, slon, ecolat, elon;
    double a, b, c, d, e, aa, bb, cc, dd, ee, g, gg, h, hh, k, kk;
    double rhs1, rhs2, sph, rad, del, daz, az, dbaz, pi, piby2;
    /*
     stalat = atof(argv[1]);
     stalon = atof(argv[2]);
     evtlat = atof(argv[3]);
     evtlon = atof(argv[4]);
  */
    pi = 3.141592654;
    piby2 = pi / 2.0;
    rad = 2. * pi / 360.0;
    sph = 1.0 / 298.257;

    scolat = piby2 - atan((1. - sph) * (1. - sph) * tan(stalat * rad));
    ecolat = piby2 - atan((1. - sph) * (1. - sph) * tan(evtlat * rad));
    slon = stalon * rad;
    elon = evtlon * rad;
    a = sin(scolat) * cos(slon);
    b = sin(scolat) * sin(slon);
    c = cos(scolat);
    d = sin(slon);
    e = -cos(slon);
    g = -c * e;
    h = c * d;
    k = -sin(scolat);
    aa = sin(ecolat) * cos(elon);
    bb = sin(ecolat) * sin(elon);
    cc = cos(ecolat);
    dd = sin(elon);
    ee = -cos(elon);
    gg = -cc * ee;
    hh = cc * dd;
    kk = -sin(ecolat);
    del = acos(fmax(-1.0, fmin(1.0, a * aa + b * bb + c * cc)));
    *delta = del / rad; // delta
}

void Correct_Pshift(PAIR* PT, double* a, char** b, int* c)
{
    int i, j, k;
    #pragma omp parallel for shared(PT, a, b, c, ne, ns, np) private(i, j, k)
    for (i = 0; i < ne * ns; i++) {
        for (j = 0; j < np; j++) {
            if (PT[j].event1 == c[i]) {
                for (k = 0; k < 2 * ns; k++) {
                    if (strcmp(PT[j].pk[k].sta, b[i]) == 0 && strcmp(PT[j].pk[k].phase, "P") == 0) {
                        a[i] = a[i] + PT[j].pk[k].arr1;
			break;
                    }
                }
                break;
            }
            if (PT[j].event2 == c[i]) {
                for (k = 0; k < 2 * ns; k++) {
                    if (strcmp(PT[j].pk[k].sta, b[i]) == 0 && strcmp(PT[j].pk[k].phase, "P") == 0) {
                        a[i] = a[i] + PT[j].pk[k].arr2;
                        break;
                    }
                }
                break;
            }
        }
    }
    #pragma omp barrier
}

void Correct_Sshift(PAIR* PT, double* a, char** b, int* c)
{
    int i, j, k;
    #pragma omp parallel for shared(PT, a, b, c, ne, ns, np) private(i, j, k)
    for (i = 0; i < ne * ns; i++) {
        for (j = 0; j < np; j++) {
            if (PT[j].event1 == c[i]) {
                for (k = 0; k < 2 * ns; k++) {
                    if (strcmp(PT[j].pk[k].sta, b[i]) == 0 && strcmp(PT[j].pk[k].phase, "S") == 0) {
                        a[i] = a[i] + PT[j].pk[k].arr1;
                        break;
                    }
                }
                break;
            }
            if (PT[j].event2 == c[i]) {
                for (k = 0; k < 2 * ns; k++) {
                    if (strcmp(PT[j].pk[k].sta, b[i]) == 0 && strcmp(PT[j].pk[k].phase, "S") == 0) {
                        a[i] = a[i] + PT[j].pk[k].arr2;
                        break;
                    }
                }
                break;
            }
        }
    }
    #pragma omp barrier
}

void SubccP(PAIR* PT, float** waveP, int* a, int i, int j)
{
    int k, kk, Npoint, Wpoint, ref_shift;
    float s_p;
    double cc, norm, normMaster, tmp;
    extern int ns;
    extern float delta, wa, wb, wf, thre_shift;
    float w, wa1;
    int t_shift = (int)(1/delta);
    s_p = PT[i].pk[2 * j + 1].arr1 - PT[i].pk[2 * j].arr1;
    if (s_p <= 0)
        PT[i].pk[2 * j].quality = 0;
    else {
        wa1 = wa;
        w = wf;
        if (wa > 0.9 * s_p)
            wa1 = 0.9 * s_p;
        if (w > 0.5 * (wa1 + wb))
            w = 0.5 * (wa1 + wb);
        ref_shift = (int)(w / delta);
        w = ref_shift * delta;
        Npoint = 2 * ref_shift;
        Wpoint = (int)((wa1 + wb) / delta - 0.5);
        PT[i].pk[2 * j].ccv = 0;
        PT[i].pk[2 * j].shift = 0;
        normMaster = 0.0;
        norm = 0.0;
        for (k = 0; k <= Wpoint; k++) {
            norm += (double)waveP[a[1] * ns + j][k + t_shift] * waveP[a[1] * ns + j][k + t_shift];
            normMaster += (double)waveP[a[0] * ns + j][k + t_shift] * waveP[a[0] * ns + j][k + t_shift];
        }
        if (norm == 0.0 || normMaster == 0.0) {
            PT[i].pk[2 * j].quality = 0;
            return;
        }
        for (k = 0; k <= Npoint; k++) {
            cc = 0.0;
            if (k <= ref_shift) {
                for (kk = ref_shift - k; kk <= Wpoint; kk++) {
                    cc += (double)waveP[a[0] * ns + j][kk - ref_shift + k + t_shift] * waveP[a[1] * ns + j][kk + t_shift];
                }
            } else {
                for (kk = 0; kk <= Wpoint - (k - ref_shift); kk++) {
                    cc += (double)waveP[a[0] * ns + j][kk + k - ref_shift + t_shift] * waveP[a[1] * ns + j][kk + t_shift];
                }
            }
            tmp = cc / (sqrt(norm) * sqrt(normMaster));
            if (fabs(tmp) > PT[i].pk[2 * j].ccv) {
                PT[i].pk[2 * j].ccv = fabs(tmp);
                PT[i].pk[2 * j].shift = k * delta - w;
            }
        }
        if (fabs(PT[i].pk[2 * j].arr1 - PT[i].pk[2 * j].arr2 + PT[i].pk[2 * j].shift) > thre_shift) {
            PT[i].pk[2 * j].quality = 0;
        }
    }
}

static void SubccS(PAIR* PT, const SArrival *a, const SArrival *b,
                   const int *components, int count, int i, int j)
{
    int Npoint, Wpoint, k, ref_shift;
    float s_p;
    int tt;
    int t_shift = (int)(1/delta);
    float w, wbs1;
    s_p = PT[i].pk[2 * j + 1].arr1 - PT[i].pk[2 * j].arr1;
    if (s_p <= 0)
        PT[i].pk[2 * j + 1].quality = 0;
    else {
        wbs1 = wbs;
        w = wfs;
        tt = 0;
        if (wbs1 > 0.5 * s_p) {
            wbs1 = 0.5 * s_p;
            tt = (int)((wbs - 0.5 * s_p) / delta - 0.5);
        }
        if (w > 0.5 * (was + wbs1)) {
            w = 0.5 * (was + wbs1);
        }
        ref_shift = (int)(w / delta);
        w = ref_shift * delta;
        Npoint = 2 * ref_shift;
        Wpoint = (int)((was + wbs1) / delta - 0.5);
        PT[i].pk[2 * j + 1].ccv = 0;
        PT[i].pk[2 * j + 1].shift = 0;
        const float *first[2], *second[2];
        double norm[2];
        for (int c = 0; c < count; c++) {
            first[c] = a->wave[components[c]] + tt + t_shift;
            second[c] = b->wave[components[c]] + tt + t_shift;
            double norm_a = 0, norm_b = 0;
            for (int t = 0; t <= Wpoint; t++) {
                norm_a += (double)first[c][t] * first[c][t];
                norm_b += (double)second[c][t] * second[c][t];
            }
            if (norm_a == 0 || norm_b == 0) {
                PT[i].pk[2 * j + 1].quality = 0;
                return;
            }
            norm[c] = sqrt(norm_a) * sqrt(norm_b);
        }
        for (k = 0; k <= Npoint; k++) {
            int lag = k - ref_shift;
            int start = lag < 0 ? -lag : 0;
            int end = lag > 0 ? Wpoint - lag : Wpoint;
            double tmp = 0;
            for (int c = 0; c < count; c++) {
                double dot = 0;
                for (int t = start; t <= end; t++)
                    dot += (double)first[c][t + lag] * second[c][t];
                tmp += dot / norm[c];
            }
            tmp /= count;
            if (fabs(tmp) > PT[i].pk[2 * j + 1].ccv) {
                PT[i].pk[2 * j + 1].ccv = fabs(tmp);
                PT[i].pk[2 * j + 1].shift = k * delta - w;
            }
        }
        if (fabs(PT[i].pk[2 * j + 1].arr1 - PT[i].pk[2 * j + 1].arr2 + PT[i].pk[2 * j + 1].shift) > thre_shift)
            PT[i].pk[2 * j + 1].quality = 0;
    }
}

/* Negative means undefined and always rejects the selected arrival. */
static double component_snr(const float *wave, float before, float after)
{
    int signal_count = (int)(after / delta - 0.5);
    int noise_count = (int)(before / delta - 0.5);
    if (!wave || signal_count <= 0 || noise_count <= 0)
        return -1;
    wave += (int)(1 / delta);
    double noise = 0, signal = 0;
    for (int j = 0; j < noise_count; j++)
        noise += (double)wave[j] * wave[j];
    wave += noise_count;
    for (int j = 0; j < signal_count; j++)
        signal += (double)wave[j] * wave[j];
    if (noise == 0 || !isfinite(noise) || !isfinite(signal))
        return -1;
    return (signal / signal_count) / (noise / noise_count);
}

void Replace(PAIR* PT, PHASEINF* PIN, int a, int b)
{
    PICK *pick = &PT[a].pk[b];
    for (int side = 0; side < 2; side++) {
        PHASEINF *picks = &PIN[PT[a].index[side]];
        for (int i = 0; i < picks->count; i++) {
            PHASE *observed = &picks->pa[i];
            if (strcmp(pick->sta, observed->sta) == 0 && strcmp(pick->phase, observed->phase) == 0) {
                if (side == 0)
                    pick->arr1 = observed->time;
                else
                    pick->arr2 = observed->time;
                break;
            }
        }
    }
}

//hanning taper before bandpass filter
void taper(float* yarray, int nlen, float start, float end)
{
    float ang, cs;
    int m1, m2, m3, m4, m5;
    int i, j, k, xi;

    m1 = (int)(nlen * start + 0.5);
    m2 = m1 + 1;

    m3 = (int)(nlen * end + 0.5);
    if (m1 <= 0 || m3 <= 0)
        return;
    ang = 3.1415926 / (float)(m1);

    for (i = 0; i <= m1; i++) {
        xi = i;
        cs = (1 - cos(xi * ang)) / 2.0;
        yarray[i] = yarray[i] * cs;
    }

    m5 = nlen - m3 - 1;
    m4 = m5 + 1;
    ang = 3.1415926 / (float)(m3);

    for (k = m2; k <= m5; k++) {
        yarray[k] = yarray[k];
    }
    for (j = m4; j < nlen; j++) {
        xi = j + 1 - nlen;
        cs = (1 - cos(xi * ang)) / 2.0;
        yarray[j] = yarray[j] * cs;
    }
}

/* remove trend a*i + b */
void rtrend(float* y, int n)
{
    int i;
    double a, b, a11, a12, a22, y1, y2;
    y1 = y2 = 0.;
    for (i = 0; i < n; i++) {
        y1 += i * y[i];
        y2 += y[i];
    }
    a12 = 0.5 * n * (n - 1);
    a11 = a12 * (2 * n - 1) / 3.;
    a22 = n;
    b = a11 * a22 - a12 * a12;
    a = (a22 * y1 - a12 * y2) / b;
    b = (a11 * y2 - a12 * y1) / b;
    for (i = 0; i < n; i++) {
        y[i] = y[i] - a * i - b;
    }
}

/* Apply the same mean removal, detrend and taper to both filter inputs. */
static void prepare_bandpass(float *wave, int npts)
{
    float sum = 0.0;
    for (int j = 0; j < npts; j++)
        sum += wave[j];
    for (int j = 0; j < npts; j++)
        wave[j] -= sum / npts;
    rtrend(wave, npts);
    float fraction = npts < 20000 ? 0.01f : 0.0001f;
    taper(wave, npts, fraction, fraction);
}
