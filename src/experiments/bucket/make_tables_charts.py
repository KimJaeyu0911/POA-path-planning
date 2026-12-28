"""
버킷 큐 실험 결과 CSV -> 요약 표(콘솔 출력) + 그래프(PNG)
사용법:  python3 make_tables_charts.py
입력:    all_final.csv  (실험 1·2: Base/Risk, 128~4096)  = small_shuf_noinit.csv + big_noinit.csv + huge_noinit.csv 를 이어 붙인 파일
         unseen.csv     (실험 3: U0/U1/U2, 128~2048)
출력:    speedup_by_size.png, unseen_speedup.png
CSV의 method 이름과 보고서 이름 대응:
  all_final.csv : Heap=이진 힙, B_K10/B_K100/B_K1000=모델 C(K=10/100/1000), C_cap1e3/C_cap1e5=모델 D(K 상한 1000/100000), config Full=Risk map
  unseen.csv    : Heap=이진 힙, C_K100=모델 C(K=100), A_cap1e3/A_cap1e5=모델 D(K 상한 1000/100000)
"""
import csv, collections
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

# 한글 폰트 (Noto Sans CJK 또는 NanumGothic 중 있는 것)
cands = [f for f in font_manager.findSystemFonts() if ('NotoSansCJK' in f and 'Regular' in f) or 'NanumGothic.ttf' in f]
if cands:
    font_manager.fontManager.addfont(cands[0])
    plt.rcParams['font.family'] = font_manager.FontProperties(fname=cands[0]).get_name()

def load(path, key):
    d = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in csv.DictReader(open(path, encoding='utf-8')):
        x = d[(r[key], int(r['size']), r['method'])]
        x['found'].append(int(r['found']))
        if r['found'] == '1':
            x['ms'].append(float(r['ms']))
        x['exp'].append(int(r['expanded'])); x['empty'].append(int(r['empty_scans']))
        x['int'].append(int(r['internal_scanned'])); x['K'].append(float(r['final_K']))
        x['same'].append(int(r['same_cost_as_heap']))
    return d

avg = lambda v: sum(v) / len(v) if v else float('nan')

def print_tables(d, conds, sizes, methods, names, last):
    for c in conds:
        print(f'\n===== {c} =====')
        print('모델 | 성공률 | ' + ' | '.join(str(s) for s in sizes) + f' | 힙 대비({last}) | 빈 버킷({last}) | 내부 비교({last}) | 최종 K | 최적성')
        for m in methods:
            sr = sum(sum(d[(c, s, m)]['found']) for s in sizes) / sum(len(d[(c, s, m)]['found']) for s in sizes) * 100
            t = [avg(d[(c, s, m)]['ms']) for s in sizes]
            sp = avg(d[(c, last, 'Heap')]['ms']) / t[-1]
            x = d[(c, last, m)]
            K = collections.Counter(x['K']).most_common(1)[0][0]
            found = sum(sum(d[(c, s, m)]['found']) for s in sizes)
            same = sum(sum(d[(c, s, m)]['same']) for s in sizes)
            print(f'{names[m]} | {sr:.1f}% | ' + ' | '.join(f'{v:.3f}ms' for v in t) +
                  f' | {sp:.2f}배 | {avg(x["empty"]):.0f} | {avg(x["int"]):.0f} | {K:g} | {same}/{found}')
        print('크기별 힙 대비 배율: ' + '; '.join(
            names[m] + ' ' + ' '.join(f'{avg(d[(c,s,"Heap")]["ms"])/avg(d[(c,s,m)]["ms"]):.2f}' for s in sizes) for m in methods if m != 'Heap'))
        print('확장 node: ' + '; '.join(names[m] + ' ' + ' '.join(f'{avg(d[(c,s,m)]["exp"]):.0f}' for s in sizes) for m in methods))

def plot(d, conds, titles, sizes, methods, labels, colors, out, ylim):
    ink, muted, grid = '#2b2b29', '#6b6a63', '#e6e5e0'
    fig, axes = plt.subplots(1, len(conds), figsize=(7 * len(conds), 4.9), sharey=True, dpi=200)
    for ax, c, title in zip(axes, conds, titles):
        ax.axhline(1, color=muted, lw=1.2, ls=(0, (4, 3)), label='이진 힙 (기준 1.0)')
        for m, l, col in zip(methods, labels, colors):
            ys = [avg(d[(c, s, 'Heap')]['ms']) / avg(d[(c, s, m)]['ms']) for s in sizes]
            ax.plot(range(len(sizes)), ys, color=col, lw=2, marker='o', ms=7, label=l, markeredgecolor='white')
        ax.set_xticks(range(len(sizes))); ax.set_xticklabels([f'{s}×{s}' for s in sizes], fontsize=9)
        ax.set_title(title, loc='left', fontweight='bold', color=ink)
        ax.grid(axis='y', color=grid); ax.set_axisbelow(True)
        for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
    axes[0].set_ylabel('이진 힙 대비 속도 (배)'); axes[0].set_ylim(0, ylim)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=len(methods) + 1, frameon=False)
    fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(out, facecolor='white')
    print('saved', out)

# 실험 1·2
d1 = load('all_final.csv', 'config')
S1 = [128, 256, 512, 1024, 2048, 4096]
M1 = ['Heap', 'B_K10', 'B_K100', 'B_K1000', 'C_cap1e3', 'C_cap1e5']
N1 = {'Heap': '이진 힙', 'B_K10': '모델 C K=10', 'B_K100': '모델 C K=100', 'B_K1000': '모델 C K=1,000',
      'C_cap1e3': '모델 D K≤1,000', 'C_cap1e5': '모델 D K≤100,000'}
print_tables(d1, ['Base', 'Full'], S1, M1, N1, 4096)
plot(d1, ['Base', 'Full'], ['Base map (균일 비용 + 장애물 팽창)', 'Risk map (위험도 α=3 + 이격 β=2)'], S1, M1[1:],
     [N1[m] for m in M1[1:]], ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4'], 'speedup_by_size.png', 6)

# 실험 3
d3 = load('unseen.csv', 'condition')
S3 = [128, 256, 512, 1024, 2048]
M3 = ['Heap', 'C_K100', 'A_cap1e3', 'A_cap1e5']
N3 = {'Heap': '이진 힙', 'C_K100': '모델 C K=100', 'A_cap1e3': '모델 D K≤1,000', 'A_cap1e5': '모델 D K≤100,000'}
C3 = ['U0_seen', 'U1_alpha2.718', 'U2_continuous']
print_tables(d3, C3, S3, M3, N3, 2048)
plot(d3, C3, ['U0. 기준 (α=3)', 'U1. 처음 보는 가중치 (α=2.718)', 'U2. 연속 위험도 (±0.1 잡음)'], S3, M3[1:],
     [N3[m] for m in M3[1:]], ['#eb6834', '#2a78d6', '#e87ba4'], 'unseen_speedup.png', 4.5)
