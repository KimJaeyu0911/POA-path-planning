/* =====================================================================================================
   R2 세밀 격자 : alpha, beta 를 각각 0 ~ 10, 0.5 간격 (21 x 21 = 441 조합)
   - risk_exp.c 의 runSens 와 같은 방식 (크기 256, 같은 map 에서 모든 조합 실행, 실행 순서는 map 마다 무작위)
   - risk_exp.c 를 그대로 include 해서 map 생성 / A* / CSV 기록 함수를 똑같이 쓴다 (원본 파일은 수정하지 않음)
   - seed 규칙도 같다 (base_seed + 256*1000 + map 번호) → 같은 base_seed 면 risk_exp sens 와 같은 map 이 나온다
     (alpha {0,1,3,5,10} x beta {0,1,2,4} 20개는 새 격자에도 들어 있으므로 기존 CSV 와 값이 일치해야 한다)

   사용 : ./risk_fine N base_seed tag   → r2_fine_<tag>.csv
   ===================================================================================================== */
#define main risk_exp_main
#include "risk_exp.c"
#undef main

#define NSTEP 21                                  /* 0, 0.5, 1, ..., 10 */
#define NCOMBO (NSTEP * NSTEP)

static void runFine(int N, unsigned base, const char *tag) {
    char fn[64]; snprintf(fn, sizeof fn, "r2_fine_%s.csv", tag);
    FILE *fp = fopen(fn, "w"); fputs(HDR, fp);
    int sz = 256;
    static int order[NCOMBO];
    for (int m = 0; m < N; m++) {
        unsigned seed = base + (unsigned)sz * 1000u + (unsigned)m;
        srand(seed);
        generateMap(sz, sz, 0.15);
        computeObstacleDistance();
        int sr, sc, gr, gc;
        if (!pickStartGoal(&sr, &sc, &gr, &gc)) continue;
        for (int k = 0; k < NCOMBO; k++) order[k] = k;
        shuffle(order, NCOMBO);
        for (int q = 0; q < NCOMBO; q++) {
            int k = order[q];
            Config cfg = { "AB", 0.5 * (k / NSTEP), 0.5 * (k % NSTEP), 1 };   /* alpha = 0.5*i, beta = 0.5*j */
            char name[32]; snprintf(name, sizeof name, "a%g_b%g", cfg.alpha, cfg.beta);
            prepareCost(&cfg);
            astar(sr, sc, gr, gc, &results[0]);
            writeRow(fp, tag, sz, m, seed, name, cfg.alpha, cfg.beta, 1, &results[0], -1, 0);
        }
        if ((m + 1) % 10 == 0) fprintf(stderr, "%s: map %d / %d\n", tag, m + 1, N);
    }
    fclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 4) { printf("usage: %s N base_seed tag\n", argv[0]); return 1; }
    int N = atoi(argv[1]); unsigned base = (unsigned)strtoul(argv[2], 0, 10);
    printf("mode=fine N=%d base_seed=%u tag=%s combos=%d\n", N, base, argv[3], NCOMBO);
    runFine(N, base, argv[3]);
    return 0;
}
