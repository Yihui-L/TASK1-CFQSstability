"""Common reference diagnostics for the two fixed nominal beta scans."""
from html import escape
from math import isclose, isfinite
import re


def _check_path(g, keys, labels, a, b, scans):
    """Cross-check the full comparison against the original transition data."""
    records = g.read(g.TRANSITION + '/path.json')['records']
    assert len(records) == len(keys)
    for i, (record, scan) in enumerate(zip(records, scans)):
        assert record['xi'] == float(labels[i])
        assert keys[i] == f"x{round(1000*record['xi']):04d}"
        for x, y in [(a[1][i], record['beta']), (a[6][i], record['phi']),
                     (b[17][i], record['n']), (b[18][i], record['T'])]:
            assert isclose(float(x), float(y), rel_tol=1e-7, abs_tol=1e-8), (keys[i], x, y)
        fine = record['fine']
        assert (scan['visible'], scan['unstable']) == (fine['vis'], fine['n'])
        assert scan['rho_unstable'] == fine['pos']
        assert abs(scan['peak_lambda'] - fine['peak']) <= 5e-13
        assert scan['rho_peak_lambda'] == fine['at']


def _read(g):
    folder = g.here + '/series/'
    meta, a, b, scans = (g.read(folder + name + '.json')
                         for name in ('meta', 'table1', 'table2', 'scan'))
    keys, colors, labels = (meta[k] for k in ('keys', 'colors', 'labels'))
    n = len(keys)
    assert n >= 5 and n == len(set(keys)) == len(colors) == len(labels) == len(scans)
    assert all(re.fullmatch(r'[a-zA-Z0-9_-]+', k) for k in keys)
    assert all(re.fullmatch(r'#[0-9A-Fa-f]{6}', color) for color in colors)
    assert all(isfinite(float(value)) for value in labels)
    assert len(set(map(float, labels))) == n
    assert len(a) == 20 and len(b) == 22 and all(len(row) == n for row in a+b)
    for aa, bb, s in zip(zip(*a), zip(*b), scans):
        g.check_column(aa, bb, s)
        assert float(aa[0]) == 1.4 and s['grid_size'] == 110
    # Both series reuse the original Case1 1.4% equilibrium, independent of position.
    i = keys.index('x0000')
    ref = g.scan[-1]
    assert scans[i]['rho_unstable'] == ref['rho_unstable']
    assert scans[i]['visible'] == ref['visible']
    assert abs(scans[i]['peak_lambda'] - ref['peak_lambda']) <= 5e-13
    for values, baseline, indices in [(a, g.a, (1, 2, 3, 4, 5, 6)), (b, g.b, (12, 17, 18))]:
        for j in indices:
            assert isclose(float(values[j][i]), float(baseline[j][-1]), rel_tol=1e-7, abs_tol=1e-8)
    if g.here == g.TRANSITION:
        _check_path(g, keys, labels, a, b, scans)
    return keys, colors, labels, a, b, scans


def _resonance(scans, captions):
    ratios = ('4/10', '4/9', '4/8', '4/7')
    crossings = []
    for s, label in zip(scans, captions):
        inside = [r for r in ratios if any(.2 <= x <= .9 for x in s['roots'][r])]
        if inside:
            crossings.append(label + ' 穿过 ' + '、'.join(inside))
    if crossings:
        return '中间区域内，' + '。'.join(crossings) + '。'
    return '在 0.2 ≤ ρ ≤ 0.9 内，各平衡均未检出 |ι| 穿过 4/10、4/9、4/8 或 4/7。'


def series_index(g, *, inputs, calculation, analysis):
    """One index for the whole analysis, including the shared DESC results."""
    return g.io_index(
        ('输入', inputs),
        ('计算', calculation),
        ('零维参数', [('series-overview', '扫描总览'), ('series-equilibria', '平衡参数'),
                    ('series-coils', '线圈与面电流'), ('series-operating', '温密与碰撞率')]),
        ('一维剖面', [('series-profiles', '温密、压强与电流密度'), ('series-rational', '旋转变换与有理面'),
                    ('series-transport', 'QA 与输运'), ('series-stability', 'Mercier 与气球模')]),
        ('二维截面', [('series-sections', '磁面与真空场对照')]),
        ('专项分析', analysis),
        ('数据', [('series-data', '表格与径向数据')]))


def data_links(g, filename, label):
    return (g.h('series-data', '表格与径向数据')
            + g.para(f'<a href="{filename}">{label}（JSON）</a>')
            + g.para('标准图表数据（JSON）　' + ' · '.join(
                f'<a href="series/{name}.json">{item}</a>' for name, item in
                [('meta','列标识'), ('table1','平衡与残差'), ('table2','线圈和运行参数'), ('scan','有理面与局部稳定性')])))


def render_series(g, *, validation='', globals_table='', operating='', rational=''):
    """Use the same quantities, normalization and units as the reference pages."""
    keys, colors, labels, a, b, scans = _read(g)
    path = g.here == g.TRANSITION
    axis = 'ξ' if path else '|I<sub>Redl</sub>| (kA)'
    columns = [axis]
    captions = []
    for key, color, label in zip(keys, colors, labels):
        value = escape(str(label))
        role = '参考' if key == 'x0000' else '终态' if path and key == 'x1000' else ''
        columns.append(f'<span style="color:{color}">{value}</span>'
                       + ('<br>' + role if role else ''))
        caption = 'ξ = '+value if path else '|I<sub>Redl</sub>| = ' + value + ' kA'
        captions.append(caption + (' · ' + role if role else ''))
    tables = g.desc_tables(a, b, scans)

    def matrix(name):
        return g.matrix(*tables[name], columns=columns)

    def plots(*pairs, kind=''):
        return g.gallery(*[('series/' + key, title) for key, title in pairs], kind=kind)

    sections = []
    for key, caption in zip(keys, captions):
        alt = caption.replace('<sub>Redl</sub>', '_Redl') + ' 的有限比压与真空场磁面'
        fig = g.figure('series/section-' + key, caption, alt)
        sections.append(fig.replace('<figure>', f'<figure id="series-{key}">', 1))
    subject = ('各列按过渡比例 ξ 排列。ξ = 0 和 ξ = 1 分别对应原参考平衡和方法二终态。'
               if path else
               '各列以最外闭合磁面处与 QA–Redl 自举驱动相容的包围净环向电流绝对值标识，单位为 kA。'
               '标有“参考”的一列沿用原 1.4% 平衡。表头取绝对值，径向电流密度图保留电流方向。')
    high_redl = max(v['redl_81_and_161_max_pct'] for v in scans)
    residuals = '、'.join(f'{max(map(float, a[i])):.4f}%' for i in (11, 14, 17))
    residual = (
        g.h('series-residual','力平衡、边界与自举电流残差')
        + g.para(subject + '各组均以名义 ⟨β⟩ = 1.4% 比较，物理量与单位沿用'
                 + g.link(g.D, 'Case1 参考平衡') + '。')
        + g.para('体力残差取 55 阶求积结果。边界三项取每场周期 192 × 192 的面积均值、均方根及采样峰值。'
                 'Redl 残差分别按 dρ 和 d(ρ²) 加权，表末取 81 面与 161 面两组网格上四项误差的最大值。'
                 '归一化定义见' + g.link(g.P, 'DESC 数值精度', '#residual') + '。')
        + matrix('residual')
        + g.para(f'在这些平衡中，法向场、总压、安培残差的最高采样峰值分别为 {residuals}。'
                 f'Redl 相对误差最高为 {high_redl:.4f}%。')
        + validation)
    parameters = (
        g.h('series-overview', '零维参数与运行范围')
        + plots(('core-n','芯部密度'), ('core-t','芯部温度'),
                ('collisionality','ρ = 0.5 处的归一化碰撞率'),
                ('range-iota','0.2 ≤ ρ ≤ 0.9 内的 |ι| 范围'))
        + g.h('series-equilibria','平衡参数')
        + g.para('表中 ⟨β⟩ 为各平衡的实际体平均比压。线圈位置固定，平衡与面电流势均采用 12 阶分辨率。')
        + matrix('parameters')
        + globals_table
        + g.h('series-coils','线圈电流与面电流势')
        + g.para('线圈电流按线圈文件约定给出单根线圈的带符号值。G<sub>sheet</sub> 是净极向面电流，'
                 'I<sub>sheet</sub> 固定为零。')
        + matrix('coils')
        + g.h('series-operating','温密比例与归一化碰撞率')
        + g.para('中径碰撞率按 QA–Redl 定义，在 ρ = 0.5 取值。密度占比取两条中平面径向弦的较大弦平均值，'
                 'Sudo 密度上限按吸收功率 0.25 MW 估算。')
        + matrix('operating')
        + operating)
    surfaces = (
        g.h('series-sections','二维截面 · 有限比压与原始真空场')
        + g.para('每幅图叠加原始真空场和对应的有限比压平衡。左侧为半个场周期处（φ = π/2），'
                 '右侧为 φ = 0。灰线和叉号表示真空场，彩线和空心圆表示有限比压平衡。')
        + '<div class="gallery surfaces">' + ''.join(sections) + '</div>')
    profiles = (
        g.h('series-profiles','一维剖面 · 温密、总压强与电流密度')
        + g.para('横坐标 ρ 为归一化环向磁通的平方根。九幅剖面图采用一致配色。')
        + plots(('temperature','电子与离子温度'), ('density','电子与离子密度'),
                ('pressure','双组分总压强'), ('current','环向体电流密度与 QA–Redl 对照'))
        + g.para('实线表示平衡的环向体电流密度，虚线表示 QA–Redl 结果。'
                 '轴处 I(0) = I′(0) = 0，薄壳平均体电流密度仍可有限。LCFS 面电流密度 K 由面电流势另行计算。')
        + g.h('series-rational','旋转变换与有理面')
        + plots(('iota','旋转变换 ι'), kind='one')
        + g.para('图中保留 DESC 的有符号 ι，表中取 |ι|。中间区域为 0.2 ≤ ρ ≤ 0.9。'
                 '交点位置覆盖全径向范围，破折号表示未检出交点。')
        + matrix('iota')
        + g.para(_resonance(scans, captions) + '有理面位置不足以判断磁岛宽度。')
        + rational
        + g.h('series-transport','准轴对称性与新经典输运')
        + plots(('qa','QA 误差 f<sub>B</sub>'), ('ripple','有效波纹度 ε<sub>eff</sub>'))
        + g.para('QA 误差与有效波纹度采用对数纵轴。有效波纹度的菱形标记为 ρ = 0.30、0.60、1.00 处的加密结果。'
                 f'三个复核位置上，常规与加密结果的最大相对差为 {max(v["ripple_refinement_pct"] for v in scans):.3f}%。')
        + g.h('series-stability','局部稳定性 · Mercier 判据与气球模')
        + plots(('mercier','Mercier 判据'), ('ballooning','无穷大 n 理想气球模最大本征值'))
        + g.para('气球模采用' + g.link(g.P, '统一 110 面网格', '#ballooning')
                 + '，仅统计 D<sub>Mercier</sub> &gt; 0 的磁面。λ<sub>max</sub> &gt; 0 表示局部理想气球模失稳。'
                 '本征值图在零点上下分别采用线性刻度。径向采样不均匀，面数占比不能直接衡量失稳区宽度。')
        + matrix('stability'))
    return residual + parameters + profiles + surfaces
