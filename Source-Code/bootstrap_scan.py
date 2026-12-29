"""Case1, fixed p(rho). Use converged signed currents, never the predictor values."""
from math import isclose


def _load(g):
    folder = g.BOOTSTRAP + '/'
    data = g.read(folder + 'bootstrap.json')
    meta, ta, tb, scans = [g.read(folder + 'series/' + tag + '.json')
                           for tag in ('meta', 'table1', 'table2', 'scan')]
    rows = data['rows']
    assert [v['case'] for v in rows] == meta['keys']
    i = meta['keys'].index('x0000')
    ref = rows[i]
    assert ref['t'] == 1 and len(rows) >= 5
    for j, (v, scan) in enumerate(zip(rows, scans)):
        spectrum = v['spectrum']
        assert v['case'] == spectrum['case']
        assert abs(float(meta['labels'][j]) - v['I']) <= .00051
        if j:
            assert v['t'] > rows[j-1]['t'] and v['I'] > rows[j-1]['I']
            assert v['par_A'] < rows[j-1]['par_A']
        assert abs(v['I_A'] + 1000*v['I']) < .01
        assert abs(v['I_A'] - v['par_A'] - v['press_A']) < .01
        assert isclose(v['n0']*v['t'], ref['n0'], rel_tol=1e-12)
        assert isclose(v['T0']/v['t'], ref['T0'], rel_tol=1e-12)
        assert isclose(v['n0']*v['T0']*3.204353268, data['pressure0_kPa'], rel_tol=1e-12)
        assert min(v['n_ratio'], v['T_ratio'], *v['chord_ratio']) >= 1
        assert .5 < v['ionu'][0] < v['ionu'][1] < 4/7
        for field, stored in (('nu_e05', 'nue'), ('nu_i05', 'nui')):
            assert isclose(scan[field], v[stored], rel_tol=1e-8)
        assert all(r < .2 or r > .9 for roots in scan['roots'].values() for r in roots)
        assert v['redl'] <= .0045 and v['force'] < .001 and v['bound'] < .01
        for a,b in ((ta[1][j],v['beta']), (tb[17][j],v['n0']), (tb[18][j],v['T0'])):
            assert isclose(float(a), b, rel_tol=1e-7, abs_tol=1e-8)
        r,y,m = (spectrum[k] for k in ('rho','lambda_max','D_Mercier'))
        assert len(y) == len(r) == len(m) == 110
        assert scan['rho_unstable'] == [x for x,l,d in zip(r,y,m) if d > 0 and l > 0]
        peak = max((l,x) for x,l,d in zip(r,y,m) if d > 0)
        assert peak[0] > 0 and abs(peak[0]-scan['peak_lambda']) < 5e-13
        assert peak[1] == scan['rho_peak_lambda']
        assert scan['visible'] == sum(x>0 for x in m)
        assert v['common']['rho'] == .6375 and v['common']['D_Mercier'] > 0
        assert spectrum['summary']['rho_unstable'] == scan['rho_unstable']
        assert peak[1] == .6375 and abs(peak[0] - spectrum['fixed_00']) < 5e-13
        assert all(.6225 < test['at'] < .6525 and test['fixed'] > 0
                   for test in spectrum['broad'].values())
    assert ref['spectrum']['summary']['rho_peak_lambda'] == .6375
    return data,rows,ref,meta['colors']


def render_bootstrap(g):
    data, w, ref, colors = _load(g)
    lo, hi = w[0], w[-1]
    gaps = data['spacing_kA']
    def num(x,d=3):
        return f'{x:.{d}f}'.replace('-', '−')
    def name(v):
        c = colors[w.index(v)]
        return f'<span style="color:{c}">{v["I"]:.3f}</span>' + (' · 参考' if v is ref else '')
    def tab(head, rows, title):
        return g.grid(['|I<sub>Redl</sub>|<br>kA'] + head, rows, title, True)
    def summary(v):
        return v['spectrum']['summary']
    def peak(v):
        return summary(v)['peak_lambda'] * 1e6
    def span(v):
        return '<br>'.join(f'{a:g}–{b:g}' if a!=b else f'{a:g}' for a,b in summary(v)['spans'])
    assert all(peak(b)<peak(a) for a,b in zip(w,w[1:]))
    assert all(summary(v)['spans']==[[.5,.7375]] for v in w)
    assert all(summary(v)['rho_unstable']==summary(ref)['rho_unstable'] for v in w)
    for key in ('40_32001','80_32001'):
        checks = [v['spectrum']['broad'][key] for v in w]
        assert all(a['fixed']>b['fixed'] for a,b in zip(checks,checks[1:]))
        assert all(.6355 <= c['at'] <= .6365 for c in checks)
    assert all(v['spectrum']['focus']['local']['at']==.5416 for v in w)
    endpoint_drop = 100*(1-peak(hi)/peak(lo))
    shift = max(abs(v['spectrum']['broad']['40_32001']['fixed'] - v['spectrum']['fixed_00']) for v in w)
    m,o,d,sub,txt = g.mi,g.mo,g.mn,g.low,g.txt
    def fn(u,index):
        return sub(m(u),index) + g.br(g.rho)
    t = m('t')
    base = txt('ref')
    intro = (
        g.para('在 Case1 名义 ⟨β⟩ = 1.4% 的'+g.link(g.D,'参考平衡','#stability')+
               '上固定总压强剖面，改变温度与密度之比。每一组温密给定后，重新求解满足 QA–Redl 自洽条件的自由边界平衡。')
        + g.note(f'<strong>六个平衡都保留了局部理想气球模不稳定区。</strong>'
                 f' 沿扫描方向，Redl 平行驱动对应的环向电流幅值从 {abs(lo["par_A"])*.001:.3f} 增至 {abs(hi["par_A"])*.001:.3f} kA。'
                 +g.link(g.TRANSITION,'分析一','#sign')+'追踪从失稳到稳定的过渡。本页在不稳定区内比较自举电流变化，为后续 M3D-C1 对照计算选取初始平衡。')
        + g.toc(('control','固定压强'), ('currents','电流分解'), ('stability','不稳定区与峰值'),
                ('local','同一磁面的响应'), ('handoff','非线性对照'), ('series-overview','平衡、截面与剖面')))
    nt = (
        g.h('control','固定总压强，改变温度与密度之比')
        +g.para('用 t 表示温度相对 1.4% 参考平衡的倍率。电子与离子的密度相同，温度相同。T 以 eV 计，e 为元电荷。')
        +g.eq(fn('T',t)+g.E+t+fn('T',base),
              fn('n',t)+g.E+g.frac(fn('n',base),t),
              fn('p',t)+g.E+d(2)+m('e')+sub(m('n'),t)+sub(m('T'),t)+g.E+fn('p',base))
        +g.para(f'六组的 n 和 T 形状均为 1 − 0.99ρ²，温密比相对参考值变为 t² 倍。轴上总压强为 {data["pressure0_kPa"]:.5f} kPa，'
                '各磁面上的 p(ρ) 和 dp/dρ 均不变。平衡改变后，几何、磁场和体积权重仍可变化，实际 ⟨β⟩ 以重算值为准。')
        +g.gallery(('operating-window','固定压强下的可选温密范围'),('current-response','温度倍率与两种电流幅值'))
        +g.para('图中菱形标出原 1.4% 平衡。左图方框与虚线标出 1.2% 的芯部温密及各自下限，曲线旁的数字为 |I<sub>Redl</sub>(1)|，单位为 kA。'
                '右图的两条曲线分别是净环向电流与其中的平行驱动贡献，两者的定义见下节。')
        +g.para(f'1.2% 参考值为 nₑ(0) = {data["n12"]:.5f} × 10¹⁹ m⁻³、Tₑ(0) = {data["T12"]:.6f} keV。'
                f'仅按这两项非递减要求，允许 {data["t_min"]:.5f} ≤ t ≤ {data["t_max"]:.5f}。'
                '各点均逐径向核对温密，并复核两条中平面弦的平均密度。每一列增幅都相对 1.2% 参考值计算。')
        +tab(['温度倍率 t','nₑ(0)<br>10¹⁹ m⁻³','Tₑ(0)<br>keV','密度增幅<br>%','温度增幅<br>%','较小弦均增幅<br>%','ν<sub>∗e</sub><br>ρ = 0.5'],
             [[name(v),num(v['t'],6),num(v['n0'],5),num(v['T0'],6),num(100*(v['n_ratio']-1)),
               num(100*(v['T_ratio']-1)),num(100*(min(v['chord_ratio'])-1)),num(v['nue'],5)] for v in w],
             '相对 1.2% 参考平衡的温密增幅')
        +g.para('相对于 1.2% 参考点，每个 1.4% 工作点都满足温密非递减条件。沿本表从上到下，温度升高而密度降低，六点代表并列的选择。'
                '中径碰撞率取 M = N = 128 的角向网格结果，电子和离子在 96 阶与 128 阶间的最大相对差小于 0.006%。'))
    mean_b2 = o('⟨')+g.sup(m('B'),d(2))+o('⟩')
    def derivative(expr):
        return g.sup(expr,o('′'))
    JdotB = sub(g.row(o('⟨'),g.bold('J'),o('·'),g.bold('B'),o('⟩')),txt('Redl'))
    current = (
        g.h('currents','平行自举驱动对净环向电流的贡献')
        +g.para('选取 QA 螺旋度 (1, 0)。自洽优化直接比较平衡与 Redl 的 ⟨J·B⟩。'
                '按 <a href="https://desc-docs.readthedocs.io/en/latest/variables.html">DESC 的变量定义</a>，'
                '<code>current Redl</code> 给出与该驱动相容的包围净环向电流。它还包含压强梯度项。')
        +g.eq(derivative(sub(m('I'),txt('Redl')))+g.E+
              g.frac(d(2)+m('π')+derivative(m('ψ'))+JdotB,mean_b2)+g.minus+
              g.frac(g.mu+sub(m('I'),txt('eq'))+derivative(m('p')),mean_b2))
        +g.para('撇号表示对 ρ 求导，ψ 为环向磁通除以 2π。依照 DESC 0.17.4 的 12 阶电流重建，在 81 个径向点上分别拟合并积分右侧两项，'
                '得到平行贡献 I<sub>∥</sub> 和压强贡献 I<sub>p′</sub>。各磁面上两者之和与原生计算的差小于 0.01 A。'
                'I<sub>eq</sub> 为平衡自身的包围环向电流。下表电流均取 ρ = 1，保留符号。')
        +tab(['I<sub>∥</sub><br>kA','I<sub>p′</sub><br>kA','I<sub>Redl</sub><br>kA','I<sub>eq</sub><br>kA','相邻幅值差<br>kA','Redl 残差<br>%'],
             [[name(v),*[num(v[k]/1000,4) for k in ('par_A','press_A','I_A','eq_A')],
               num(gaps[j-1],4) if j else '—',num(v['redl']*100,4)] for j,v in enumerate(w)],
             '环向电流的重建与自洽误差')
        +g.para(f'表格和剖面图按 |I<sub>Redl</sub>(1)| 递增排列。相邻幅值差为 {min(gaps):.3f}–{max(gaps):.3f} kA，平均 {sum(gaps)/len(gaps):.3f} kA。'
                '取点时先用固定几何下的 Redl 预测，再用自由边界求解得到的电流调整高温侧间距。'
                '直接复用原参考点。两个用于定标或调整间距的试算点未列入这六组。选点未使用气球模结果。')
        +g.para('五个新平衡都从原参考平衡独立出发。固定线圈位置与给定的温密，联合调整线圈电流、LCFS、等离子体电流剖面、总环向磁通和面电流势。'
                '保持真空场的 R₀、A 和 G，沿用 BoundaryError 默认归一化、QA–Redl 自洽、旋转变换及运行约束。QA 与 Mercier 取低权重。'
                '每个平衡均通过嵌套磁面、体力、边界、Redl 和环路电流复核。气球模仅作后处理。')
        +g.para(f'两端相比，中径 ν<sub>∗e</sub> 从 {lo["nue"]:.5f} 降至 {hi["nue"]:.5f}，'
                f'|I<sub>∥</sub>| 增加 {abs(hi["par_A"]-lo["par_A"])*.001:.3f} kA，'
                f'|I<sub>p′</sub>| 只增加 {abs(hi["press_A"]-lo["press_A"]):.1f} A。'
                '净环向电流的变化主要来自平行驱动项。虽然 p′ 固定，压强项中的平衡电流和磁场仍会变化。')
        +g.para('在 0.2 ≤ ρ ≤ 0.9 内，六点的 |ι| 介于 0.51531 和 0.56914 之间。'
                '所有 |ι| = 4/8 的交点都落在 ρ = 0.138–0.148 或 0.947–0.948 附近。'
                '原参考点还在 ρ ≈ 0.00469 处穿过 4/9。完整位置见<a href="#series-rational">有理面表</a>。'))
    response = (
        g.h('stability','在不稳定区内比较峰值与径向范围')
        +g.para('按'+g.link(g.P,'统一加密标准','#ballooning')+'，每个平衡使用相同的 110 个径向点。'
                '在每个磁面取 32 个场线标签和 33 个相位上的最大本征值，沿场范围为 ±40π，共 16 001 点。'
                '只在 D<sub>Mercier</sub> &gt; 0 的磁面上判读局部理想气球模，λ<sub>max</sub> &gt; 0 表示不稳定。')
        +g.gallery(('susceptibility','峰值随电流幅值的变化'),('spectrum-map','逐磁面比较本征值符号与 Mercier 掩码'))
        +g.para('左图按实际电流间距绘制，纵轴放大峰值的差异。右图按电流顺序等距排列，横坐标保留实际采样位置。'
                '加密区的点数较多，不稳定面数占比不能直接表示径向宽度。')
        +tab(['不稳定面<br>/ 有效面','连续正值采样段<br>ρ','峰值位置<br>ρ','峰值<br>10⁻⁶','相对参考<br>%','共同有效面中<br>不稳定面数'],
             [[name(v),f'{summary(v)["unstable"]} / {summary(v)["visible"]}',span(v),num(summary(v)['rho_peak_lambda'],5),
               num(peak(v),2),num(100*(peak(v)/peak(ref)-1),2),n] for v,n in zip(w,data['common_unstable'])],
             '各平衡的峰值、正值采样段与相同磁通坐标上的比较')
        +g.para(f'最后一列只取六个平衡均通过 Mercier 筛选的 {data["common_visible"]} 个径向点。'
                '表中区间端点为连续正值段的首末采样点，真实变号位置还受径向分辨率限制。')
        +g.note(f'<strong>从低电流端到高电流端，峰值降低 {endpoint_drop:.2f}%，正值采样段保持在 ρ = 0.5000–0.7375。</strong>'
                ' 在这六个点上，峰值随电流幅值增加逐点下降。统一网格上的峰位均为 ρ = 0.6375。'
                '这一变化没有带来稳定性反转，也无法说明采样面之间的真实变号位置完全相同。')
        +g.sub('复核主峰对沿场网格的敏感性')
        +g.para('在 0.6225 ≤ ρ ≤ 0.6525 取 61 点，固定 α = ζ₀ = 0。为避免峰位移动影响比较，下表在同一 ρ* = 0.6375 读取本征值，单位为 10⁻⁶。'
                '第二组将沿场步长减半，第三组将计算长度加倍并保留原步长。末列是这三种设置在同一位置的极差。')
        +tab(['±40π<br>16 001 点','±40π<br>32 001 点','±80π<br>32 001 点','极差'],
             [[name(v), *[num(x,3) for x in values], num(max(values)-min(values),3)] for v in w
              for values in [[v['spectrum']['fixed_00']*1e6]+[v['spectrum']['broad'][key]['fixed']*1e6
                                                             for key in ('40_32001','80_32001')]]],
             '主峰附近同一位置的场线长度和分辨率检查')
        +g.para(f'沿场步长减半使各点的本征值最多改变 {shift*1e6:.3f} × 10⁻⁶，低、高电流端之差为 {peak(lo)-peak(hi):.3f} × 10⁻⁶。'
                '这三种沿场设置下的本征值均为正，六点的峰值排序保持不变。'
                '额外径向加密后，这条场线的峰位在 ρ = 0.6355–0.6365 之间。检查只覆盖这条场线，不能代替对平衡误差和其他场线的全面收敛检验。'))
    common = (
        g.h('local','在参考峰所在磁面比较平行驱动和磁剪切')
        +g.para(f'取参考平衡最不稳定的 ρ* = 0.6375，各点在这里的 −dp/dρ 均为 {data["grad_kPa"]:.4f} kPa。'
                '图中差值以 1.4% 参考平衡为零点，图例为 |I<sub>Redl</sub>(1)|，单位为 kA。'
                '右图的竖虚线为 ρ*，磁剪切 ŝ = −(ρ/ι) dι/dρ。')
        +g.gallery(('parallel-drive','相对参考平衡的 ⟨J·B⟩<sub>Redl</sub> 变化量','Redl 平行电流驱动对参考剖面的偏差'),('shear-response','磁剪切的变化量'))
        +tab(['ι(ρ*)','ŝ(ρ*)','λ<sub>max</sub>(ρ*)<br>10⁻⁶','沿场加密<br>±40π','区间加倍<br>±80π','局部角加密<br>±40π'],
             [[name(v),num(v['common']['iota'],6),num(v['common']['shear'],6),num(v['common']['lambda_max']*1e6,2),
              *[num(v['spectrum']['focus'][test]['peak']*1e6,2) for test in ('40_32001','80_32001','local')]] for v in w],
             '参考峰位置的物理量和 ρ 约为 0.54 处的独立网格检查')
        +g.para('后三列单独复核分析一中出现窄峰的区域，给出局部最大本征值，单位为 10⁻⁶。'
                '前两种复核在 0.535 ≤ ρ ≤ 0.541 取 61 点，固定 α = ζ₀ = 0，沿场各取 32 001 点。'
                '最后一列在原步长下测得的局部峰位置附近取 13 个径向点，对 α 和 ζ₀ 各取 9 点，沿场取 32 001 点。'
                '六个局部角加密窗口的最大值都出现在右端 ρ = 0.5416，不能把它解释成另一个独立的窄峰。')
        +g.para('不同磁面的变化方向并不完全相同。从原参考点到 47.978 kA，主峰降低，'
                '但 ρ = 0.5416 处的局部角加密值由 443.42 增至 444.76（10⁻⁶）。'
                '因此，主峰的排序不能直接推广到整个径向区间。')
        +g.para('固定 p(ρ) 也固定了归一化磁通坐标上的压强导数。实际空间梯度还取决于 ∇ρ。'
                '碰撞率、电流分布、旋转变换、磁剪切和边界几何随平衡一起变化，无法从上述对比中单独分离自举电流的因果作用。'))
    next_steps = (
        g.h('handoff','为 M3D-C1 选取初始平衡')
        +g.para(f'优先比较低电流端、原参考点和高电流端，分别对应 |I<sub>Redl</sub>(1)| = {lo["I"]:.3f}、{ref["I"]:.3f}、{hi["I"]:.3f} kA。'
                '其余三点可检验端点之间的变化是否连续。建议先在相同网格和耗散设置下检查初始平衡保持与线性阶段，再比较非线性饱和幅度及压强重分布。')
        +g.para('若进一步比较自举电流源项的演化，应在同一初态下对照固定背景电流与自洽更新两种处理，避免重复计入平衡已有的自举电流。'
                '本页仅包含 DESC 局部理想气球模结果，尚未计算 M3D-C1 线性增长率或非线性饱和。')
        +g.para('<a href="bootstrap.json">查看温密倍率、电流分解、径向本征值与加密检查数据（JSON）</a>'))
    return intro+nt+current+response+common+next_steps
