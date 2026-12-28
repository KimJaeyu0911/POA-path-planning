/* 버킷 큐 실험을 "크기별 최종 (α, β)"로 다시 돌리는 프로그램 (노트북 7장).
   원본 small_shuf_noinit.c / big_noinit.c 의 runBucket·prepareNoisy·astar 를 그대로 #include 해서 쓰고, main 만 바꿨다.
   (원본은 patched/ 의 사본이다: MAXNB 만 키웠다. 크기 128 의 (6.5, 10) 은 칸 비용이 최대 약 14.2 라서
    K 가 1e5 까지 오르면 버킷이 약 152 만 개 필요한데, 원본의 MAXNB = 1,200,000 으로는 모자란다.)

   사용: ./bucket_size N base_seed size alpha beta cfg outfile [start_map]
   - map 마다 srand(base_seed + size*1000 + map) → 같은 인자면 같은 map 과 같은 실행 순서 (원본은 srand(time) 이라 재현할 수 없었다)
   - map 하나(6행)를 쓸 때마다 flush → 중단되면 start_map 부터 이어서 실행할 수 있다
   - 절전/최대 절전이 map 실행 중에 끼면(QPC 시간과 '절전을 뺀 시간'이 어긋남) 그 map 은 버리고 같은 seed 로 다시 실행한다 */
#define main bucket_orig_main
#include BUCKET_ORIG
#undef main

#ifdef _WIN32
static double unbiasedMs(void) { ULONGLONG t = 0; QueryUnbiasedInterruptTime(&t); return (double)t / 1e4; }   /* 100ns 단위 → ms, 절전 시간은 포함하지 않음 */
#else
static double unbiasedMs(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec * 1e3 + ts.tv_nsec / 1e6; }
#endif

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "사용: %s N base_seed size alpha beta cfg outfile [start_map]\n", argv[0]); return 2; }
    int N = atoi(argv[1]); unsigned long base = strtoul(argv[2], NULL, 10); int sz = atoi(argv[3]);
    double al = atof(argv[4]), be = atof(argv[5]); const char *cfg = argv[6], *outf = argv[7];
    int start = argc > 8 ? atoi(argv[8]) : 0;
    /* 방식 : 0=힙  1..3=모델 C(K=10,100,1000)  4..5=모델 D(K 상한 1e3, 1e5) — 원본과 같음 */
    const char *nm[6] = { "Heap", "B_K10", "B_K100", "B_K1000", "C_cap1e3", "C_cap1e5" };   /* CSV에 쓰는 옛 이름 */
    const char *label[6] = { "Heap", "C_K10", "C_K100", "C_K1000", "D_cap1e3", "D_cap1e5" };   /* 화면에 쓰는 보고서 이름 (모델 C = 고정, 모델 D = 적응) */
    ALPHA = al; BETA = be; SIGMA = 0;
    FILE *fp = fopen(outf, start ? "ab" : "wb");
    if (!fp) { fprintf(stderr, "파일을 열 수 없음: %s\n", outf); return 3; }
    if (!start) fprintf(fp, "config,size,map,method,found,ms,expanded,cost,heap_cost,same_cost_as_heap,empty_scans,internal_scanned,rebuilds,final_K,seed,alpha,beta,redo\n");
    double succ[6] = { 0 }, tS[6] = { 0 }, tAll[6] = { 0 }, ex[6] = { 0 }, em[6] = { 0 }, sc[6] = { 0 }, rb[6] = { 0 }, fk[6] = { 0 }, same[6] = { 0 };
    int ran = 0, redos = 0;
    for (int m = start; m < N; m++) {
        unsigned long seed = base + (unsigned long)sz * 1000UL + (unsigned long)m;
        Out O[6]; int redo = 0;
        for (;; redo++) {
            srand((unsigned)seed);
            double u0 = unbiasedMs(), q0 = nowMs();
            int a = 0, b = 0, c = 0, d = 0; generateMap(sz, sz, 0.15); computeObstacleDistance();
            int picked = pickStartGoal(&a, &b, &c, &d);
            prepareNoisy();
            memset(O, 0, sizeof(O));
            if (picked) {
                int ord[6] = { 0, 1, 2, 3, 4, 5 };                       /* 실행 순서를 map마다 무작위로 섞어 캐시 순서 효과 제거 (원본과 같음) */
                for (int q = 5; q > 0; q--) { int z = rand() % (q + 1), t = ord[q]; ord[q] = ord[z]; ord[z] = t; }
                for (int q = 0; q < 6; q++) switch (ord[q]) {
                    case 0: astar(a, b, c, d, &results[0]);
                            O[0].found = results[0].found; O[0].ms = results[0].timeMs; O[0].expanded = results[0].expanded; O[0].cost = results[0].cost; break;
                    case 1: O[1] = runBucket(a, b, c, d, 10, 0); break;
                    case 2: O[2] = runBucket(a, b, c, d, 100, 0); break;
                    case 3: O[3] = runBucket(a, b, c, d, 1000, 0); break;
                    case 4: KCAP = 1e3; O[4] = runBucket(a, b, c, d, 1, 1); break;
                    case 5: KCAP = 1e5; O[5] = runBucket(a, b, c, d, 1, 1); break;
                }
            }
            double dq = nowMs() - q0, du = unbiasedMs() - u0;
            if (dq - du > 200.0 && redo < 5) { fprintf(stderr, "map %d: 절전 감지(QPC와 절전 제외 시간의 차 %.0f ms) → 같은 seed로 다시 실행\n", m, dq - du); redos++; continue; }
            if (dq - du > 200.0) fprintf(stderr, "map %d: 절전이 계속 감지되어 마지막 측정을 그대로 사용\n", m);
            break;
        }
        for (int k = 0; k < 6; k++) {
            int sm = O[k].found && O[0].found && fabs(O[k].cost - O[0].cost) < 1e-6;
            tAll[k] += O[k].ms; ex[k] += O[k].expanded; em[k] += O[k].emptyScans; sc[k] += O[k].cmpScanned; rb[k] += O[k].rebuilds;
            if (O[k].found) { succ[k]++; tS[k] += O[k].ms; same[k] += sm; if (k >= 4) fk[k] += log10(O[k].finalK); }
            fprintf(fp, "%s,%d,%d,%s,%d,%.5f,%d,%.6f,%.6f,%d,%lld,%lld,%d,%g,%lu,%g,%g,%d\n", cfg, sz, m, nm[k], O[k].found, O[k].ms, O[k].expanded,
                    O[k].found ? O[k].cost : -1, O[0].found ? O[0].cost : -1, sm, O[k].emptyScans, O[k].cmpScanned, O[k].rebuilds, k ? O[k].finalK : 0,
                    seed, al, be, redo);
        }
        fflush(fp); ran++;
    }
    fclose(fp);
    printf("== %s %d alpha=%g beta=%g (이번 실행 map %d개: %d~%d, 절전 재실행 %d회)\n", cfg, sz, al, be, ran, start, N - 1, redos);
    for (int k = 0; ran && k < 6; k++)
        printf("  %-9s succ=%5.1f%% succ_ms=%8.4f all_ms=%8.4f spd=%5.2f exp=%8.0f empty=%10.0f internal=%9.0f same=%3.0f rebuild=%.2f K=10^%.2f\n",
               label[k], 100 * succ[k] / ran, tS[k] / succ[k], tAll[k] / ran, (tS[0] / succ[0]) / (tS[k] / succ[k]), ex[k] / ran, em[k] / ran, sc[k] / ran,
               same[k], rb[k] / ran, k >= 4 ? fk[k] / succ[k] : 0);
    return 0;
}
