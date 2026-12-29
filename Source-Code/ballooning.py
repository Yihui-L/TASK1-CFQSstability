"""Case1 local ideal ballooning. Validate the saved spectra before building any table."""
import math

BASE = {0.01, *(i / 40 for i in range(1, 41))}
GRID = sorted(BASE | {i / 160 for i in range(80, 121)} | {i / 2000 for i in range(1060, 1101)})
FOCUS = ('40_16001', '40_32001', '80_32001', 'local')


def check_spectrum(data, scan):
    r = data['rho']
    y, d = data['lambda_max'], data['D_Mercier']
    assert r == GRID and len(y) == len(d) == scan['grid_size'] == 110
    assert all(math.isfinite(x) for x in y + d)
    assert data['repeated_max_abs'] <= 5e-13
    for name in ('shear','iota','alpha_index','zeta0_index'):
        assert len(data[name]) == len(r) and all(math.isfinite(x) for x in data[name])
    assert all(i in range(32) for i in data['alpha_index'])
    assert all(i in range(33) for i in data['zeta0_index'])
    for mask, stats in [(BASE, data['base']), (GRID, scan)]:
        valid = [j for j, u in enumerate(r) if u in mask and d[j] > 0]
        positive = [r[j] for j in valid if y[j] > 0]
        peak = max(valid, key=y.__getitem__)
        assert (stats['visible'], stats['unstable']) == (len(valid), len(positive))
        assert stats['rho_unstable'] == positive
        assert stats['rho_peak_lambda'] == r[peak]
        assert abs(stats['peak_lambda'] - y[peak]) < 5e-13
    assert all(scan[key] == val for key, val in data['summary'].items())
    for label in FOCUS:
        v = data['focus'][label]
        if label == 'local':
            assert round(1e4*(v['rho1']-v['rho0'])) == 12
        else:
            assert (v['rho0'], v['rho1']) == (.535, .541)
        assert 0 <= v['visible'] <= (13 if label == 'local' else 61)
        if v['visible']:
            assert math.isfinite(v['peak']) and v['rho0'] <= v['at'] <= v['rho1']
    if 'additional_window' in data:
        extra = data['additional_window']
        assert extra['sample'] == y[r.index(extra['center'])]
        for name in FOCUS:
            v = extra['tests'][name]
            assert round(1e4*(v['rho1']-v['rho0'])) == (12 if name == 'local' else 60)
            assert math.isfinite(v['peak']) and v['rho0'] <= v['at'] <= v['rho1']


def check_transition(t, start, end):
    assert t['coordinates']['rho'] == GRID
    for xi, curve in [(0, start), (1, end)]:
        idx = t['coordinates']['xi'].index(xi)
        assert curve['lambda_max'] == t['lambda_max'][idx]
        assert [d > 0 for d in curve['D_Mercier']] == t['mercier_positive'][idx]


def compare_surfaces(ref, final, checks):
    ii = [i for i, r in enumerate(GRID) if r in ref['summary']['rho_unstable']]
    assert checks['reference_unstable_rho'] == [GRID[i] for i in ii]
    assert checks['lambda_reference'] == [ref['lambda_max'][i] for i in ii]
    during = [final['lambda_max'][i] if final['D_Mercier'][i] > 0 else None for i in ii]
    assert checks['lambda_optimized'] == during
    assert checks['valid_after'] == sum(y is not None for y in during)
    assert checks['lambda_all_max'] == max(final['lambda_max'])


def fmt(x):
    return f'{x:.5f}'.rstrip('0').rstrip('.')


def scaled(x):
    return f'{1e6*x:+.3f}'.replace('-', '−')


def spans(positive):
    intervals = []
    for i, r in enumerate(GRID):
        if r in positive:
            if i and GRID[i-1] in positive:
                intervals[-1][1] = r
            else:
                intervals.append([r, r])
    return '、'.join(fmt(a) if a == b else f'{fmt(a)}–{fmt(b)}' for a, b in intervals) or '无'


def standard(g):
    return (g.h('ballooning', '局部理想气球模的统一复核网格')
            + g.para('用 DESC 的 <code>ideal ballooning lambda</code> 计算局部理想气球模。复核时固定已保存的平衡，合并三组径向网格，按 ρ 去重。')
            + g.grid(['径向网格', '采样位置', '步长 Δρ', '新增磁面', '累计磁面'], [
                ['基础网格', 'ρ = 0.01，另取 0.025 至 1', '0.025', '41', '41'],
                ['中径加密', '0.50 ≤ ρ ≤ 0.75', '0.00625', '30', '71'],
                ['局部加密', '0.530 ≤ ρ ≤ 0.550', '0.0005', '39', '110']],
                '气球模采样区间及去重后的面数', True)
            + g.para('在每个磁面上取 32 个场线标签 α ∈ [0, 2π) 和 33 个偏移角 ζ₀ ∈ [−π/2, π/2]。沿场线从 −40π 到 40π 取 16 001 点。每组求最大本征值，再取全部 1 056 组中的最大值 λ<sub>max</sub>(ρ)。')
            + g.para('磁面标量采用 M = N = 64，另以 M = N = 48 复核。在每个采样位置用 M = N = 64 直接计算 Mercier 判据。仅对 D<sub>Mercier</sub> &gt; 0 的磁面统计和绘图。λ<sub>max</sub> &gt; 0 表示局部失稳，未计入的磁面不作判稳。')
            + g.sub('窄峰与近零本征值的局部复核')
            + g.para('先取 α = ζ₀ = 0，在 0.535 ≤ ρ ≤ 0.541 上按 0.0001 的步长取 61 个位置。分别改变沿场离散和场线长度，检查本征值符号。')
            + g.grid(['检查项', '沿场区间', '沿场点数', '径向与角度采样'], [
                ['基准', '±40π', '16 001', '61 个径向点，α = ζ₀ = 0'],
                ['步长减半', '±40π', '32 001', '径向点和角度不变'],
                ['长度加倍', '±80π', '32 001', '保留基准步长、径向点和角度'],
                ['角度加密', '±40π', '32 001', '基准局部峰值周围 13 个径向点，9 × 9 组角度']],
                '沿磁力线和局部角度加密')
            + g.para('角度加密时，ρ 取基准窗口内最大值位置及其两侧各 6 点，Δρ = 0.0001。α 和 ζ₀ 分别在 [−π/16, π/16] 和 [−π/32, π/32] 内均匀采样。局部复核单独列示，不并入 110 面全角度统计。')
            + g.note('不稳定面数取决于采样密度，不能用它代替失稳区宽度。报告正值采样范围时保留间断。固定窗口之外若出现可疑窄峰，应在实际峰位另行复核。已有结果按各页注明的网格解读。'))


def focus_table(g, profiles, labels):
    rows = []
    for item, label in zip(profiles, labels):
        checks = item['focus']
        values = [scaled(checks[k]['peak']) if checks[k]['visible'] else '—' for k in FOCUS]
        angle = checks['local']
        rows.append([label, *values, fmt(angle['at']) if angle['visible'] else '—'])
    missing = any('—' in row for row in rows)
    return (g.sub('局部窗口的分辨率复核')
            + g.para('以下仅列 ρ ≈ 0.538 附近的局部最大值，单位为 10⁻⁶。前三列在 0.535 至 0.541 范围内取 α = ζ₀ = 0。最后一组在各自局部最大值附近加密径向点和角度。')
            + g.grid(['平衡', '±40π<br>16 001 点', '±40π<br>32 001 点', '±80π<br>32 001 点',
                      '角度加密<br>±40π，32 001 点', '角度加密<br>峰值 ρ'], rows,
                     '局部窗口沿场和角度分辨率复核', True)
            + g.para('表中各列的极值只适用于对应窗口和角度。峰值落在窗口边缘时，不能将该位置认作峰顶。'
                     + ('破折号表示该窗口内没有符合 Mercier 筛选条件的采样面。' if missing else '')
                     + '全径向判读采用上方的 110 面统计。'))


def data_link(g):
    return g.para('<a href="ballooning.json">查看逐面本征值、Mercier 判据与局部复核数据（JSON）</a>')


def reference_checks(g, profiles):
    test = profiles[5]['focus']
    short, long = (test[key]['peak'] for key in ('40_16001', '80_32001'))
    sensitivity = ''
    if short < 0 and long < 0 and abs(long) < .5 * abs(short):
        sensitivity = g.note('场线长度会影响部分负本征值。1.2% 平衡在上述窗口内保持沿场步长不变，'
                             f'将区间从 ±40π 延长至 ±80π 后，局部最大值从 {scaled(short)} × 10⁻⁶ '
                             f'变为 {scaled(long)} × 10⁻⁶。符号保持为负，其绝对值尚不能用作已收敛的稳定裕度。')
    return (g.para('各点均采用' + g.link(g.P, '110 面统一网格', '#ballooning') +
                   '。径向采样不均匀，正值采样点的比例不等于失稳区宽度。')
            + focus_table(g, profiles, g.bms) + sensitivity
            + window_table(g, profiles[5], '1.2% 参考平衡') + data_link(g))


def common_note(g, checks):
    active = [x for x in checks['lambda_optimized'] if x is not None]
    n = len(checks['reference_unstable_rho'])
    if not active:
        return g.note('参考平衡的正值面在终态均不满足 Mercier 筛选条件，无法比较。')
    negative = sum(x < 0 for x in active)
    return g.note(f'参考平衡有 {n} 个正值面。优化后，其中 {len(active)} 个仍满足 Mercier 筛选条件，'
                  f'{negative} 个的本征值转为负值。只比较这组共同磁面，终态的最大本征值为 '
                  f'{scaled(max(active))} × 10⁻⁶。')


def overview(g, reference, methods):
    rows = []
    for label, item in zip(['参考平衡', '方法一', '方法二'], [reference, *methods]):
        old, new = item['base'], item['summary']
        rows.append([label, scaled(old['peak_lambda']), fmt(old['rho_peak_lambda']),
                     scaled(new['peak_lambda']), fmt(new['rho_peak_lambda']), spans(new['rho_unstable'])])
    return (g.sub('加密前后的峰值与位置')
            + g.para('两次后处理使用相同的平衡文件。本征值单位为 10⁻⁶。正值范围取实际采样点，不外推区间端点。')
            + g.grid(['平衡', '41 面峰值', '峰值 ρ', '110 面峰值', '峰值 ρ', '110 面正值范围 ρ'],
                     rows, '两套网格的局部气球模峰值和正值范围', True)
            + g.para('方法二的参考平衡和终态分别对应' +
                     g.link(g.TRANSITION, '优化路径过渡', '#sign') +
                     '中的 ξ = 0 和 ξ = 1。两端点采用相同的 110 面网格、逐面本征值和 Mercier 筛选条件。'))

def reference_summary(profiles):
    positive = []
    for j, item in enumerate(profiles, start=1):
        s = item['summary']
        if s['unstable']:
            positive.append(f"{j/5:.1f}% 平衡的 {s['visible']} 个有效面中有 {s['unstable']} 个正值面，"
                            f"采样范围为 ρ = {spans(s['rho_unstable'])}。"
                            f"最大本征值为 {s['peak_lambda']*1e6:.3f} × 10⁻⁶，位于 ρ = {fmt(s['rho_peak_lambda'])}。")
    result = ''.join(positive)
    if not positive:
        return '七个平衡的有效面中均未检出正本征值。'
    if len(positive) < len(profiles):
        result += '其余比压点在有效面中均未检出正值。'
    return result + '各平衡的温密比例和线圈电流不同，不能据此确定唯一的临界比压。'


def window_table(g, item, label):
    band = item['additional_window']
    checks = band['tests']
    rows = []
    names = ('16 001 点 · ±40π', '32 001 点 · ±40π', '32 001 点 · ±80π', '角度加密 · 32 001 点 · ±40π')
    for key, name in zip(FOCUS, names):
        v = checks[key]
        rows.append([name, fmt(v['rho0'])+'–'+fmt(v['rho1']), fmt(v['at']), scaled(v['peak'])])
    return (g.sub(label+'的弱剪切区补充检查')
            + g.para(f"在统一网格的 ρ = {fmt(band['center'])} 处，λ<sub>max</sub> 为 {scaled(band['sample'])} × 10⁻⁶。"
                     "这一处在固定的局部复核窗口之外。针对该磁面附近的弱剪切区，再以 Δρ = 0.0001 单独扫描。")
            + g.grid(['检查项', 'ρ 范围', '峰值 ρ', '局部峰值（10⁻⁶）'], rows, label+'的补充扫描', True)
            + g.para('前三行取 α = ζ₀ = 0。最后一行取 9 × 9 组局部角度。表中的局部峰值与 110 面全角度扫描分开统计。'))
