"""Local ideal ballooning. Validate the saved spectra before building any table."""
import math

BASE = {0.01, *(i / 40 for i in range(1, 41))}
GRID = sorted(BASE | {i / 160 for i in range(80, 121)} | {i / 2000 for i in range(1060, 1101)})
FOCUS = ('40_16001', '40_32001', '80_32001', 'local')
OUTER = [i / 160 for i in range(120, 161)]


def check_spectrum(data, scan, *, allow_empty=False):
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
        assert (stats['visible'], stats['unstable']) == (len(valid), len(positive))
        assert stats['rho_unstable'] == positive
        if not valid:
            assert allow_empty and stats['rho_peak_lambda'] is None and stats['peak_lambda'] is None
            continue
        peak = max(valid, key=y.__getitem__)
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


def spans(positive, grid=GRID):
    intervals = []
    for i, r in enumerate(grid):
        if r in positive:
            if i and grid[i-1] in positive:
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


def focus_table(g, profiles, labels, section=None, *, joint=False):
    rows = []
    for item, label in zip(profiles, labels):
        checks = item['focus']
        values = [scaled(checks[k]['peak']) if checks[k]['visible'] else '—' for k in FOCUS]
        angle = checks['local']
        rows.append([label, *values, fmt(angle['at']) if angle['visible'] else '—'])
    missing = any('—' in row for row in rows)
    return ((g.h(section, '局部窗口的分辨率复核') if section else g.sub('局部窗口的分辨率复核'))
            + g.para('以下仅列 ρ ≈ 0.538 附近的局部最大值，单位为 10⁻⁶。第 2 至第 4 列在 0.535 至 0.541 范围内取 α = ζ₀ = 0。最后一组在各自局部最大值附近加密径向点和角度。')
            + g.grid(['平衡', '±40π<br>16 001 点', '±40π<br>32 001 点', '±80π<br>32 001 点',
                      '角度加密<br>±40π，32 001 点', '角度加密<br>峰值 ρ'], rows,
                     '局部窗口沿场和角度分辨率复核', True)
            + g.para('表中各列的极值只适用于对应窗口和角度。峰值落在窗口边缘时，不能将该位置认作峰顶。'
                     + ('破折号表示该窗口内没有符合 Mercier 筛选条件的采样面。' if missing else '')
                     + ('全径向判读结合统一网格与外侧网格。' if joint else '全径向判读采用上方的 110 面统计。')))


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
    return (focus_table(g, profiles, g.bms, section='window') + sensitivity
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
                     '中的 ξ = 0 和 ξ = 1。与各自对应的端点逐面核对，110 个径向位置的本征值和 Mercier 筛选结果均吻合。'))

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


def check_outer(curve, *, case2_schedule=True):
    out = curve['outer']
    assert out['rho'] == OUTER and len(OUTER) == 41
    assert out['repeated_max_abs'] <= 5e-13
    for field in ('D_Mercier', 'lambda_max', 'shear', 'iota'):
        assert len(out[field]) == len(OUTER) and all(map(math.isfinite, out[field]))
    for field, count in [('alpha_index', 32), ('zeta0_index', 33)]:
        assert len(out[field]) == len(OUTER) and all(i in range(count) for i in out[field])
    common = set(GRID) & set(OUTER)
    assert len(common) == 11
    for r in common:
        i, j = GRID.index(r), OUTER.index(r)
        assert abs(curve['lambda_max'][i] - out['lambda_max'][j]) <= 5e-13
        assert (curve['D_Mercier'][i] > 0) == (out['D_Mercier'][j] > 0)
        if not case2_schedule and out['D_Mercier'][j] > 0:
            assert (curve['lambda_max'][i] > 0) == (out['lambda_max'][j] > 0)
    y, stats = out['lambda_max'], out['summary']
    valid = [j for j, d in enumerate(out['D_Mercier']) if d > 0]
    pos = [OUTER[j] for j in valid if y[j] > 0]
    assert (stats['visible'], stats['unstable']) == (len(valid), len(pos))
    assert stats['rho_unstable'] == pos
    if valid:
        peak = max(valid, key=y.__getitem__)
        assert stats['rho_peak_lambda'] == OUTER[peak] and stats['peak_lambda'] == y[peak]
    else:
        assert not case2_schedule and stats['rho_peak_lambda'] is None and stats['peak_lambda'] is None
    if case2_schedule and curve['case'] in ('b12', 'b14'):
        check = out['line_checks']
        inner = (.78125, .7875) if curve['case']=='b12' else (.725, .73125)
        assert check['rho'] == sorted({OUTER[peak], *inner, .875, .9, .90625, .93125, .9375})
    if 'line_checks' in out:
        check = out['line_checks']
        assert check['rho'] and check['rho']==sorted(set(check['rho']))
        assert set(check['rho']) <= set(GRID) | set(OUTER)
        for stage in FOCUS[:3]:
            sample = check['tests'][stage]
            assert len(sample['peak']) == len(check['rho']) == len(sample['zero_angle'])
            for j, r in enumerate(check['rho']):
                base = out if r in OUTER else curve
                idx = base['rho'].index(r)
                assert base['D_Mercier'][idx] > 0
                peak_value = sample['peak'][j]
                assert math.isfinite(peak_value) and math.isfinite(sample['zero_angle'][j])
                assert peak_value >= sample['zero_angle'][j]
                if stage == '40_16001':
                    assert abs(peak_value - base['lambda_max'][idx]) <= 5e-13


def case4_sign(labels, profiles, *, joint=True):
    positive,nonpositive,missing = [],[],[]
    for label,item in zip(labels,profiles):
        tests = [item['summary']]
        if joint:
            tests.append(item['outer']['summary'])
        if any(t['unstable'] for t in tests):
            positive.append(label)
        elif any(t['visible'] for t in tests):
            nonpositive.append(label)
        else:
            missing.append(label)
    parts = []
    for points,note in ((positive,'检出局部理想气球模失稳。'),
                        (nonpositive,'在有效采样面上未检出正本征值。'),
                        (missing,'没有通过 Mercier 筛选的采样面，无法判稳。')):
        if points:
            subject = '七个工作点均' if len(points)==len(labels) else '、'.join(points)+' 的工作点'
            parts.append(subject+note)
    return ('合并两组径向网格后，' if joint else '在统一网格上，')+''.join(parts)


def case4_overview(g, profiles):
    rows,missed=[],[]
    joint = sorted(set(GRID) | set(OUTER))
    assert len(joint)==140
    for label,item in zip(g.bms,profiles):
        outer = item['outer']
        valid = {}
        for scan in (outer,item):
            valid.update({r:v for r,v,d in zip(scan['rho'],scan['lambda_max'],scan['D_Mercier']) if d>0})
        positive = {r for r,v in valid.items() if v>0}
        main = item['summary']
        if positive and not main['unstable']:
            missed.append(label)
        counts = [f"{s['unstable']} / {s['visible']}" for s in (item['base'],main)]
        peak = max(valid,key=valid.get,default=None)
        stats = [scaled(valid[peak]),fmt(peak),spans(positive,joint)] if valid else ['—']*3
        rows.append([label,*counts,f'{len(positive)} / {len(valid)}',*stats])
    return (g.para('气球模在各平衡求解后计算。'+case4_sign(g.bms,profiles))
            + g.para('下表给出失稳面数与有效面数。仅统计 D<sub>Mercier</sub> &gt; 0 的磁面，在这些磁面上 λ<sub>max</sub> &gt; 0 表示局部失稳。'
                     '在'+g.link(g.P,'统一 110 面网格','#ballooning')+'之外补充外侧采样，重复位置沿用统一网格的结果。')
            + g.grid(['名义 ⟨β⟩','基础 41 面','统一 110 面','合并 140 面','合并峰值<br>（10⁻⁶）',
                      '峰值 ρ','合并正值采样范围 ρ'],rows,'Case4 局部气球模的径向采样与峰值',True)
            + (g.note('在 '+'、'.join(missed)+' 的参考平衡中，统一网格未检出正值，外侧补充采样检出失稳。') if missed else '')
            + g.para('采样间隔随 ρ 变化，失稳面数占比不能作为失稳区宽度。比压、温密比例、电流和磁面几何同时变化，离散扫描只能标出检出失稳的工作点。')
            + g.para(g.link(g.D4,'查看统一网格的径向剖面','#stability')+' · '
                     +g.link(g.D4,'查看外侧磁面与沿场复核','#outer')+'。'))


def case4_checks(g, profiles):
    rows,tests,changes=[],[],[]
    mesh=longer=to_positive=0
    for beta,profile in zip(g.bms,profiles):
        out = profile['outer']
        s = out['summary']
        rows.append([beta, f"{s['unstable']} / {s['visible']}", scaled(s['peak_lambda']) if s['visible'] else '—',
                     fmt(s['rho_peak_lambda']) if s['visible'] else '—',spans(s['rho_unstable'], OUTER) if s['visible'] else '—'])
        if 'line_checks' not in out:
            continue
        check = out['line_checks']
        for j,r in enumerate(check['rho']):
            peaks = [check['tests'][stage]['peak'][j] for stage in FOCUS[:3]]
            zero = check['tests']['40_16001']['zero_angle'][j]
            mesh += (peaks[0]>0) != (peaks[1]>0)
            longer += (peaks[0]>0) != (peaks[2]>0)
            to_positive += peaks[0]<=0<peaks[2]
            if min(peaks)<=0<max(peaks):
                changes.append(beta+' 的 ρ = '+fmt(r))
            tests.append([beta,fmt(r),scaled(zero),*map(scaled,peaks)])
    convergence = ''
    if tests:
        signs = ('在'+'、'.join(changes)+' 处，最大本征值的符号随沿场设置改变。这些采样点的判稳仍有数值不确定性。'
                 if changes else '抽查的各个磁面在三种沿场设置下的判稳结果一致。')
        summary=(f'在选取的 {len(tests)} 个磁面上，固定 ±40π 的积分范围，将沿场网格从 16,001 点加密到 32,001 点，'
                 f'有 {mesh} 个磁面的最大本征值变号。保持原步长，将积分范围延长到 ±80π，有 {longer} 个磁面变号，'
                 f'其中 {to_positive} 个由非正变为正。抽查集中在峰值和近零区域，变号面数不代表径向占比。')
        convergence=(g.sub('代表磁面的角度和沿场复核')
                     + g.para(summary)
                     + g.para('本征值以 10⁻⁶ 为单位。第三列在基准设置下只取 α = ζ₀ = 0。后三列在每个磁面上分别取 32 × 33 组角度的最大值。')
                     + g.grid(['名义 ⟨β⟩','ρ','α = ζ₀ = 0','±40π<br>16 001 点','±40π<br>32 001 点',
                               '±80π<br>32 001 点'],tests,'代表磁面的气球模分辨率复核',True)
                     + g.para(signs))
    return (g.h('outer','外侧磁面的气球模峰值')
            + g.para('在 0.75 ≤ ρ ≤ 1 另取 41 个磁面，Δρ = 0.00625，角度、沿场离散及 Mercier 筛选规则与统一网格相同。'
                     '其中 11 面与统一网格重合。'+g.link('Case4','查看去重后的 140 面统计','#ballooning')+'。')
            + g.gallery(('ballooning-outer','外侧 41 个磁面上的局部理想气球模最大本征值'),kind='one')
            + g.grid(['名义 ⟨β⟩','不稳定面 / 有效面','外侧峰值（10⁻⁶）','峰值 ρ','正值采样范围 ρ'],
                     rows,'外侧 41 个磁面的独立统计',True)
            + (g.para('破折号表示外侧没有满足 Mercier 条件的磁面，无法据此判断稳定性。')
               if any(not p['outer']['summary']['visible'] for p in profiles) else '')
            + convergence
            + focus_table(g, profiles, g.bms, section='window', joint=True)
            + g.para('固定窗口用于比较不同剖面。改变场线长度可能影响负本征值的绝对大小。符号一致不能证明稳定裕度已经收敛。')
            + data_link(g)
            + g.para('查看原始表格（JSON）　<a href="table1.json">平衡参数与残差</a> · '
                     '<a href="table2.json">线圈与运行参数</a> · '
                     '<a href="scan.json">旋转变换与稳定性统计</a>'))


def case2_sign(profiles):
    primary = [d['summary']['unstable'] > 0 for d in profiles]
    outer = [d['outer']['summary']['unstable'] > 0 for d in profiles]
    if primary == outer == [False]*5 + [True]*2:
        return ('0.2% 至 1.0% 的五个平衡在有效采样面上均未检出正本征值。'
                '1.2% 和 1.4% 均出现局部理想气球模失稳。')
    return '各比压点按 Mercier 判据为正的采样面分别统计。'


def case2_overview(g, profiles):
    def counts(stats):
        return f"{stats['unstable']} / {stats['visible']}"
    rows = []
    for label, d in zip(g.bms, profiles):
        base, main = d['base'], d['summary']
        rows.append([label, counts(base), counts(main), scaled(main['peak_lambda']),
                     fmt(main['rho_peak_lambda']), spans(main['rho_unstable'])])
    return (g.para('七个参考平衡均在求解后计算气球模。' + case2_sign(profiles))
            + g.para('下表对比同一平衡在原 41 面网格和' + g.link(g.P, '统一 110 面网格', '#ballooning') +
                     '上的结果。面数按“不稳定面数 / 有效面数”列出，仅统计 Mercier 判据为正的磁面。')
            + g.grid(['名义 ⟨β⟩', '原 41 面', '统一 110 面', '110 面峰值<br>（10⁻⁶）',
                      '峰值 ρ', '正值采样范围 ρ'], rows, 'Case2 参考平衡的气球模复核', True)
            + g.para('统一网格在 ρ = 0.50 至 0.75 加密。为分辨更外侧的峰值，另在 ρ = 0.75 至 1 加密。'
                     + g.link(g.D2, '查看全径向剖面', '#stability') + ' · '
                     + g.link(g.D2, '查看外侧峰值与正值范围', '#outer') + '。'))


def case2_checks(g, profiles):
    rows = []
    ranges = []
    joint = sorted(set(GRID) | set(OUTER))
    for label, d in zip(g.bms, profiles):
        s = d['outer']['summary']
        rows.append([label, f"{s['unstable']} / {s['visible']}", scaled(s['peak_lambda']),
                     fmt(s['rho_peak_lambda']), spans(s['rho_unstable'], OUTER)])
        positive = set(s['rho_unstable']) | set(d['summary']['rho_unstable'])
        if positive:
            ranges.append(label+' 平衡的正值采样范围为 ρ = '+spans(positive, joint))
    return (g.h('outer', '外侧磁面的气球模峰值')
            + g.para('原 41 面扫描中，1.2% 和 1.4% 的峰值均位于 ρ = 0.825。该位置超出了统一网格的加密区。'
                     '因此对七个平衡在 0.75 ≤ ρ ≤ 1 另取 41 个磁面，Δρ = 0.00625。角度、沿场离散及 Mercier 筛选规则保持不变。')
            + g.gallery(('ballooning-outer', '外侧 41 个磁面上的局部理想气球模最大本征值'), kind='one')
            + g.grid(['名义 ⟨β⟩', '不稳定面 / 有效面', '外侧峰值（10⁻⁶）', '峰值 ρ', '正值采样范围 ρ'],
                     rows, '外侧 41 个磁面的独立统计', True)
            + g.para('每组有 11 个位置与统一网格重合，新增 30 个位置。两套网格单独统计。'
                     '表中范围以实际检出正值的首、末采样点为界，未插值求解零点。')
            + (g.note('合并两套网格并去重后，共有 140 个径向位置。沿场取 ±40π、16 001 点时，'
                      +'，'.join(ranges)+'。') if ranges else '')
            + outer_lines(g, profiles)
            + focus_table(g, profiles, g.bms, section='window')
            + g.para('七个比压点采用同一径向窗口，便于与 Case1 对照。'
                     '场线长度加倍时，负本征值的绝对值可能明显变化。符号一致不能证明稳定裕度已经收敛。')
            + data_link(g))


def outer_lines(g, profiles):
    rows = []
    changes = []
    for beta, profile in zip(g.bms[-2:], profiles[-2:]):
        check = profile['outer']['line_checks']
        tests = check['tests']
        for j, r in enumerate(check['rho']):
            zero = tests['40_16001']['zero_angle'][j]
            peaks = [tests[stage]['peak'][j] for stage in FOCUS[:3]]
            if min(peaks) <= 0 < max(peaks):
                changes.append(beta+' 的 ρ = '+fmt(r))
            rows.append([beta, fmt(r), scaled(zero), *map(scaled, peaks)])
    selected = profiles[-2]['outer']['line_checks']
    j = selected['rho'].index(.9)
    tests = selected['tests']
    note = ''
    if tests['40_16001']['zero_angle'][j] < 0 < min(v['peak'][j] for v in tests.values()):
        note = g.note('1.2% 平衡在 ρ = 0.90 的结果对角度选择敏感。沿场取 ±40π、16 001 点时，'
                      '只取 α = ζ₀ = 0 会得到负值。扫描全部角度后，三组沿场设置的最大本征值均为正。')
    sensitivity = ('在'+'、'.join(changes)+' 处，最大本征值的符号随沿场设置改变。'
                   '这些采样点的判稳仍有数值不确定性。' if changes else
                   '两组平衡各抽查 8 个磁面，三种沿场设置的最大本征值符号一致。该检查只针对所列位置。')
    return (g.sub('峰值与变号附近的沿场复核')
            + g.para('对 1.2% 和 1.4% 平衡，选择峰值位置、正值区两端及区间内的代表磁面。'
                     '本征值单位为 10⁻⁶。第三列只取 α = ζ₀ = 0，'
                     '沿场区间为 ±40π，共 16 001 点。后三列对 32 × 33 组角度取最大值。')
            + g.grid(['名义 ⟨β⟩', 'ρ', 'α = ζ₀ = 0', '±40π<br>16 001 点', '±40π<br>32 001 点',
                      '±80π<br>32 001 点'], rows, '外侧气球模的角度和沿场分辨率复核', True)
            + g.para(sensitivity) + note)
