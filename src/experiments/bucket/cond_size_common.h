/* 실험 3(처음 보는 비용 구조에서의 강건성)을 "크기별 최종 (α, β)" 기준으로 다시 돌리는 프로그램 (노트북 7-8).
   원본 small_shuf_noinit.c / big_noinit.c(= unseen.c 와 같은 runBucket·prepareNoisy·astar)를 #include 하고 main 만 바꿨다.
   모델은 원래 실험 3과 같은 4개: 이진 힙, 모델 C(고정 배율 K=100), 모델 D(적응 배율, K 상한 1,000 / 100,000).
   조건은 (α, β, σ) 인자로 받는다: U0 = (크기별 α, β, 0), U1 = (α를 원래 U1과 같은 비율로 줄인 값, β, 0), U2 = (크기별 α, β, σ=0.1 잡음).

   사용: ./cond_size N base_seed size alpha beta sigma cond outfile [start_map]
   - map 마다 srand(base_seed + size*1000 + map): 세 조건이 같은 map·start·goal 을 쓴다(잡음 난수만 다름)
   - map 하나(4행)를 쓸 때마다 flush → 중단되면 start_map 부터 이어서 실행
   - 절전/최대 절전이 map 실행 중에 끼면 그 map 은 버리고 같은 seed 로 다시 실행 */
#define main bucket_orig_main
#include BUCKET_ORIG
#undef main

#ifdef _WIN32
static double unbiasedMs(void) { ULONGLONG t = 0; QueryUnbiasedInterruptTime(&t); return (double)t / 1e4; }   /* 절전 시간을 포함하지 않는 시계 */
#else
static double unbiasedMs(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec * 1e3 + ts.tv_nsec / 1e6; }
#endif

int main(int argc, char **argv) {
    if (argc < 9) { fprintf(stderr, "사용: %s N base_seed size alpha beta sigma cond outfile [start_map]\n", argv[0]); return 2; }
    int N = atoi(argv[1]); unsigned long base = strtoul(argv[2], NULL, 10); int sz = atoi(argv[3]);
    double al = atof(argv[4]), be = atof(argv[5]), sg = atof(argv[6]); const char *cond = argv[7], *outf = argv[8];
    int start = argc > 9 ? atoi(argv[9]) : 0;
    const char *label[4] = { "Heap", "C_K100", "D_cap1e3", "D_cap1e5" };   /* 화면에 쓰는 보고서 이름 (모델 C = 고정, 모델 D = 적응) */
    const char *nm[4] = { "Heap", "B_K100", "C_cap1e3", "C_cap1e5" };      /* CSV에 쓰는 옛 이름: B_K100 = 모델 C(고정 K=100), C_cap* = 모델 D(충돌률로 K를 올림) */
    ALPHA = al; BETA = be; SIGMA = sg;
    FILE *fp = fopen(outf, start ? "ab" : "wb");
    if (!fp) { fprintf(stderr, "파일을 열 수 없음: %s\n", outf); return 3; }
    if (!start) fprintf(fp, "condition,size,map,method,found,ms,expanded,cost,heap_cost,same_cost_as_heap,empty_scans,internal_scanned,rebuilds,final_K,seed,alpha,beta,sigma,redo\n");
    int ran = 0, redos = 0; double succ[4] = { 0 }, tS[4] = { 0 };
    for (int m = start; m < N; m++) {
        unsigned long seed = base + (unsigned long)sz * 1000UL + (unsigned long)m;
        Out O[4]; int redo = 0;
        for (;; redo++) {
            srand((unsigned)seed);
            double u0 = unbiasedMs(), q0 = nowMs();
            int a = 0, b = 0, c = 0, d = 0; generateMap(sz, sz, 0.15); computeObstacleDistance();
            int picked = pickStartGoal(&a, &b, &c, &d);
            prepareNoisy();
            memset(O, 0, sizeof(O));
            if (picked) {
                int ord[4] = { 0, 1, 2, 3 };                                   /* 실행 순서를 map마다 무작위로 섞는다 (원본과 같음) */
                for (int q = 3; q > 0; q--) { int z = rand() % (q + 1), t = ord[q]; ord[q] = ord[z]; ord[z] = t; }
                for (int q = 0; q < 4; q++) switch (ord[q]) {
                    case 0: astar(a, b, c, d, &results[0]);
                            O[0].found = results[0].found; O[0].ms = results[0].timeMs; O[0].expanded = results[0].expanded; O[0].cost = results[0].cost; break;
                    case 1: O[1] = runBucket(a, b, c, d, 100, 0); break;
                    case 2: KCAP = 1e3; O[2] = runBucket(a, b, c, d, 1, 1); break;
                    case 3: KCAP = 1e5; O[3] = runBucket(a, b, c, d, 1, 1); break;
                }
            }
            double dq = nowMs() - q0, du = unbiasedMs() - u0;
            if (dq - du > 200.0 && redo < 5) { fprintf(stderr, "map %d: 절전 감지(QPC와 절전 제외 시간의 차 %.0f ms) → 같은 seed로 다시 실행\n", m, dq - du); redos++; continue; }
            if (dq - du > 200.0) fprintf(stderr, "map %d: 절전이 계속 감지되어 마지막 측정을 그대로 사용\n", m);
            break;
        }
        for (int k = 0; k < 4; k++) {
            int sm = O[k].found && O[0].found && fabs(O[k].cost - O[0].cost) < 1e-6;
            if (O[k].found) { succ[k]++; tS[k] += O[k].ms; }
            fprintf(fp, "%s,%d,%d,%s,%d,%.5f,%d,%.6f,%.6f,%d,%lld,%lld,%d,%g,%lu,%g,%g,%g,%d\n", cond, sz, m, nm[k], O[k].found, O[k].ms, O[k].expanded,
                    O[k].found ? O[k].cost : -1, O[0].found ? O[0].cost : -1, sm, O[k].emptyScans, O[k].cmpScanned, O[k].rebuilds, k ? O[k].finalK : 0,
                    seed, al, be, sg, redo);
        }
        fflush(fp); ran++;
    }
    fclose(fp);
    printf("== %s %d alpha=%g beta=%g sigma=%g (이번 실행 map %d개: %d~%d, 절전 재실행 %d회)\n", cond, sz, al, be, sg, ran, start, N - 1, redos);
    for (int k = 0; ran && k < 4; k++) printf("  %-9s succ=%5.1f%% ms=%9.3f spd=%5.2f\n", label[k], 100 * succ[k] / ran, tS[k] / succ[k], (tS[0] / succ[0]) / (tS[k] / succ[k]));
    return 0;
}
