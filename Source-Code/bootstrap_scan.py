"""Case1, fixed p(rho). Use converged signed currents, never the predictor values."""
from math import isclose
from series import data_links, render_series, series_index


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
        assert .01 <= v['nue'] <= 1 and .01 <= v['nui'] <= 1
        assert float(tb[19][j]) > 1.e-5 and float(tb[21][j]) <= 100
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
        i0 = r.index(.6375)
        assert abs(v['common']['lambda_max']-y[i0]) < 5e-13
        assert spectrum['fixed_00'] <= v['common']['lambda_max'] + 5e-13
        assert all(abs(test['fixed']-test['values'][30]) < 5e-13 and test['rho'][30] == .6375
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
    previous = data['previous']
    assert len(previous)==6 and previous[2]['case']==ref['case']
    assert isclose(previous[2]['I'],ref['I']) and isclose(previous[2]['peak_lambda']*1e6,peak(ref))
    assert lo['t'] < data['old_t_min'] and hi['t'] > data['old_t_max']
    def drive(v):
        return abs(v['par_A'])/1000
    pp = drive(previous[-1])-drive(previous[0])
    net0 = previous[-1]['I']-previous[0]['I']
    dp = drive(hi)-drive(lo)
    net = hi['I']-lo['I']
    factor=dp/pp
    assert factor > 1 and min(gaps)>0
    endpoint_drop = 100*(1-peak(hi)/peak(lo))
    shift = max(abs(v['spectrum']['broad']['40_32001']['fixed'] - v['spectrum']['fixed_00']) for v in w)
    m,o,d,sub,txt = g.mi,g.mo,g.mn,g.low,g.txt
    def fn(u,index):
        return sub(m(u),index) + g.br(g.rho)
    t = m('t')
    base = txt('ref')
    intro = (
        g.para('以 Case1 名义 ⟨β⟩ = 1.4% 的'+g.link(g.D,'参考平衡','#stability')+
               '为起点，固定总压强剖面并改变温密比例。自洽自举电流和气球模本征值如何变化？'
               +g.link(g.TRANSITION,'分析一','#sign')+f'追踪气球模转稳路径。本页比较仍有局部失稳的 {len(w)} 个主扫描平衡，为后续 M3D-C1 研究选取初态。')
        +series_index(g, inputs=[('control','等压温密组合')],
                      calculation=[('solve','自由边界求解与选点'),('series-residual','平衡残差')],
                      analysis=[('currents','电流分解'),('previous','原扫描对照'),('stability','峰值与不稳定区'),
                                ('local','同一磁面响应'),('selection','同温密对照'),('handoff','M3D-C1 初态')]))

    nt = (
        g.h('control','固定总压强，改变温度与密度之比')
        +g.para('用 t 表示温度相对 1.4% 参考平衡的倍率。电子与离子的密度相同，温度相同。T 以 eV 计，e 为元电荷。')
        +g.eq(fn('T',t)+g.E+t+fn('T',base),
              fn('n',t)+g.E+g.frac(fn('n',base),t),
              fn('p',t)+g.E+d(2)+m('e')+sub(m('n'),t)+sub(m('T'),t)+g.E+fn('p',base))
        +g.para(f'n 和 T 的归一化形状均为 1 − 0.99ρ²，T/n 相对参考值变为 t² 倍。轴上总压强为 {data["pressure0_kPa"]:.5f} kPa，'
                'p(ρ) 和 dp/dρ 保持不变。磁场和体积权重随平衡变化，实际 ⟨β⟩ 以各点求解值为准。')
        +g.para(f'原 1.2% 参考值为 nₑ(0) = {data["n12"]:.5f} × 10¹⁹ m⁻³、Tₑ(0) = {data["T12"]:.6f} keV，'
                f'对应原来的倍率约束 {data["old_t_min"]:.5f} ≤ t ≤ {data["old_t_max"]:.5f}。'
                '本次允许芯温、芯密度或弦平均密度低于这组参考值。')
        +g.para('主扫描采用的温度倍率 t 依次为 '+'、'.join(f'{v["t"]:g}' for v in w)+'。t = 1 时直接沿用原 1.4% 参考平衡。'))
    solve = (
        g.h('solve','自由边界求解与扫描点选择')
        +g.para('先用固定几何下的 Redl 响应估算温密比例。每组新温密都从同一 1.4% 参考平衡出发，'
                '固定线圈位置与给定的温密，联合调整线圈电流、LCFS、等离子体电流剖面、总环向磁通和面电流势。'
                '采用官方 DESC 0.17.4 和 BoundaryError 默认归一化。QA 与 Mercier 取低权重。')
        +g.items('R₀、A、G 相对真空场偏差各不超过 0.15%，体平均比压相对目标偏差不超过 0.8%。',
                 '要求磁面嵌套，归一化体力残差低于 10⁻³，三项边界残差峰值各低于 1%，Redl 相对误差不超过 0.45%。'
                 '体力核对 43 和 55 阶求积，边界核对 128² 与 192² 网格，Redl 比较两种权重与两种径向分辨率。',
                 '中径电子和离子归一化碰撞率均要求在 0.01–1 内，优选 0.03–0.5。采样面最小碰撞率须大于 10⁻⁵，保留 Sudo 密度上限。',
                 '在 0.2 ≤ ρ ≤ 0.9 内要求 |ι| 避开 4/10、4/9、4/8 和 4/7。')
        +g.para(f'除复用的参考点外，共有 {len(data["selection"]["trials"])} 个候选平衡通过验收。'
                '主扫描保留电流两端和参考点，中间点按净环向电流幅值尽可能均匀分布。气球模仅在平衡验收后计算。'))
    operating = (
        g.sub('相对 1.2% 参考平衡的温密变化')
        +g.para('各行代表独立的 1.4% 工作点。变化为负表示低于 1.2% 参考值。')
        +tab(['温度倍率 t','nₑ(0)<br>10¹⁹ m⁻³','Tₑ(0)<br>keV','密度变化<br>%','温度变化<br>%','两条弦平均密度<br>变化较小值 %','ν<sub>∗e</sub><br>ρ = 0.5'],
             [[name(v),num(v['t'],6),num(v['n0'],5),num(v['T0'],6),num(100*(v['n_ratio']-1),2),
               num(100*(v['T_ratio']-1),2),num(100*(min(v['chord_ratio'])-1),2),num(v['nue'],5)] for v in w],
             '温密参数以及相对 1.2% 参考平衡的变化')
        +g.para('主扫描低电流端的密度较高、温度较低，高电流端相反。电子碰撞率超过优选上限的两点为 '+ ' 和 '.join(name(z) for z in w if z['nue'] > .5)
                +' kA，其中最低电流点的离子碰撞率也超过 0.5。这些点仍满足硬约束，但若要求两种碰撞率都在优选区间内，'
                +f'本组可用的净电流幅值范围缩小至 {min(z["I"] for z in w if .03<=z["nue"]<=.5 and .03<=z["nui"]<=.5):.3f}–{hi["I"]:.3f} kA。'))
    rational = g.para(f'在 0.2 ≤ ρ ≤ 0.9 内，全部入选平衡的 |ι| 介于 {min(v["ionu"][0] for v in w):.5f} 和 {max(v["ionu"][1] for v in w):.5f} 之间，'
                      '仍经过 8/15 和 6/11。可在'+g.link(g.CURRENT_ISLANDS,'分析二的磁岛分析','#islands')+
                      '中对照 SIESTA 终态的周期轨道和插值复核结果。')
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
        +g.para(f'按 |I<sub>Redl</sub>(1)| 递增排列。相邻幅值差为 {min(gaps):.3f}–{max(gaps):.3f} kA，平均 {sum(gaps)/len(gaps):.3f} kA。')
        +g.gallery(('operating-window','等压温密组合与原来的工程下限'),('current-response','温度倍率与两种电流幅值'))
        +g.para('菱形标出原 1.4% 参考平衡。左图方框及虚线标出 1.2% 参考点和原温密下限，曲线旁的数字为 |I<sub>Redl</sub>(1)|，单位为 kA。'
                '右图浅蓝带为原六点的净环向电流幅值范围。灰色叉号为通过平衡验收的其他候选解，连线只连接主扫描点。')
        +g.para(f'低、高电流端相比，中径 ν<sub>∗e</sub> 从 {lo["nue"]:.5f} 降至 {hi["nue"]:.5f}，'
                f'|I<sub>∥</sub>| 增加 {dp:.3f} kA，|I<sub>p′</sub>| 变化 {abs(hi["press_A"]-lo["press_A"]):.1f} A。'
                '净环向电流的变化主要来自平行驱动项。虽然 p′ 固定，压强项中的平衡电流和磁场仍会变化。'))
    turns = [(a,b) for a,b in zip(w,w[1:]) if peak(b)>peak(a)]
    trend = ('峰值随电流幅值逐点降低。' if not turns else
             '峰值随电流幅值增加总体下降，但在'+ '、'.join(
                 f' {a["I"]:.3f} 到 {b["I"]:.3f} kA 之间回升了 {100*(peak(b)/peak(a)-1):.2f}%'
                 for a,b in turns)+'。')
    response = (
        g.h('stability','在不稳定区内比较峰值与径向范围')
        +g.para('按'+g.link(g.P,'统一加密标准','#ballooning')+'，每个平衡使用相同的 110 个径向点。'
                '在每个磁面取 32 个场线标签和 33 个相位上的最大本征值，沿场范围为 ±40π，共 16 001 点。'
                '只在 D<sub>Mercier</sub> &gt; 0 的磁面上判读局部理想气球模，λ<sub>max</sub> &gt; 0 表示不稳定。')
        +g.gallery(('susceptibility','峰值随电流幅值的变化'),('spectrum-map','逐磁面比较本征值符号与 Mercier 掩码'))
        +g.para('左图按实际电流间距绘制，浅蓝带标示原六点电流范围。空心三角标出 t = 1.16 的附加对照，虚线连接温密相同的两个解。'
                '右图将主扫描按电流顺序等距排列，横坐标保留实际采样位置。'
                '加密区的点数较多，不稳定面数占比不能直接表示径向宽度。')
        +tab(['不稳定面<br>/ 有效面','连续正值采样段<br>ρ','峰值位置<br>ρ','峰值<br>10⁻⁶','相对参考<br>%','共同有效面中<br>不稳定面数'],
             [[name(v),f'{summary(v)["unstable"]} / {summary(v)["visible"]}',span(v),num(summary(v)['rho_peak_lambda'],5),
               num(peak(v),2),num(100*(peak(v)/peak(ref)-1),2),n] for v,n in zip(w,data['common_unstable'])],
             '各平衡的峰值、正值采样段与相同磁通坐标上的比较')
        +g.para(f'最后一列只取各平衡均通过 Mercier 筛选的 {data["common_visible"]} 个径向点。'
                '表中区间端点为连续正值段的首末采样点，真实变号位置还受径向分辨率限制。')
        +g.note(f'<strong>从低电流端到高电流端，峰值由 {peak(lo):.2f} 变至 {peak(hi):.2f}（10⁻⁶），'
                f'相对变化 {num(-endpoint_drop,2)}%。</strong> '+trend+
                '这些平衡都存在局部不稳定磁面，无法由此确定致稳阈值。')
        +g.para(f'相对于原 1.4% 参考平衡，低端峰值上升 {100*(peak(lo)/peak(ref)-1):.2f}%，高端峰值下降 '
                f'{100*(1-peak(hi)/peak(ref)):.2f}%。两端差异主要来自低电流一侧。')
        +g.sub('复核参考峰所在磁面对沿场网格的敏感性')
        +g.para('在 0.6225 ≤ ρ ≤ 0.6525 取 61 点，固定 α = ζ₀ = 0。为避免峰位移动影响比较，下表在同一 ρ* = 0.6375 读取本征值，单位为 10⁻⁶。'
                '第二组将沿场步长减半，第三组将计算长度加倍并保留原步长。末列是这三种设置在同一位置的极差。')
        +tab(['±40π<br>16 001 点','±40π<br>32 001 点','±80π<br>32 001 点','极差'],
             [[name(v), *[num(x,3) for x in values], num(max(values)-min(values),3)] for v in w
              for values in [[v['spectrum']['fixed_00']*1e6]+[v['spectrum']['broad'][key]['fixed']*1e6
                                                             for key in ('40_32001','80_32001')]]],
             '主峰附近同一位置的场线长度和分辨率检查')
        +g.para(f'固定这条场线和磁面，沿场步长减半使本征值最多改变 {shift*1e6:.3f} × 10⁻⁶。'
                '七个平衡在这里的最大值都出现在 α = ζ₀ = 0。此项复核只衡量沿场离散的影响，不能代表平衡与几何的全部数值误差。'))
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
                '局部窗口内的最大值可能出现在端点，不能直接解释为独立的窄峰。')
        +g.para('固定 p(ρ) 也固定了归一化磁通坐标上的压强导数。实际空间梯度还取决于 ∇ρ。'
                '碰撞率、电流分布、旋转变换、磁剪切和边界几何随平衡一起变化，无法从上述对比中单独分离自举电流的因果作用。'))
    screened = data['selection']
    sample = screened['trials']
    assert {z['case'] for z in sample if z['main']} == {v['case'] for v in w if v is not ref}
    for z in sample:
        assert z['volume'] < .001 and z['boundary'] < .01 and z['redl'] <= .0045
        assert .5 < z['iota_core_abs'][0] < z['iota_core_abs'][1] < 4/7
    p1,p2 = screened['same_t']
    assert p1['main'] and not p2['main'] and p1['t'] == p2['t'] == 1.16
    same = next(z for z in w if z['case']==p1['case'])
    assert same['spectrum']['lambda_max'] == p1['spectrum']['lambda_max']
    assert all(z['spectrum']['summary']['peak_lambda'] > 0 for z in [p1,p2])
    col = data['nu_replay']
    max96 = max(abs(m/n-1) for z in col.values() for m,n in zip(z['n96'],z['n128']))
    max192 = max(abs(m/n-1) for z in col.values() if 'n192' in z for m,n in zip(z['n128'],z['n192']))
    max256 = max(abs(m/n-1) for z in col.values() if 'n256' in z for m,n in zip(z['n128'],z['n256']))
    pair = (
        g.h('selection','温密相同，自由边界解的电流可以不同')
        +g.para('从其余候选解中选取一个与主扫描温密相同的平衡，单独对照。该解未计入主扫描统计量。')
        +g.para(f'在 t = 1.16 时，两次求解取相同的密度和温度，轴值分别为 {same["n0"]:.5f} × 10¹⁹ m⁻³ 和 {same["T0"]:.6f} keV。'
                '两次均从同一参考平衡出发，使用不同的求积精度、目标权重和步长控制，按同一组条件验收。'
                '再对这两个平衡单独比较相同 110 个采样点的气球模。')
        +g.grid(['平衡','|I<sub>∥</sub>|<br>kA','|I<sub>Redl</sub>|<br>kA','ν<sub>∗e</sub><br>ρ = 0.5','ι(0)','ι(1)','λ 峰值<br>10⁻⁶','峰位 ρ'],
                [[label,num(drive(z)),num(z['I']),num(z['nue'],5),num(z['iota0'],5),num(z['iota1'],5),
                  num(peak(z),2),num(summary(z)['rho_peak_lambda'],5)] for label,z in [('主扫描',p1),('附加对照',p2)]],
                '固定温密时的两个自洽自由边界解',True)
        +g.note(f'<strong>温密不变时，附加对照的净电流幅值增大 {p2["I"]-p1["I"]:.3f} kA，气球模峰值也升高了 '
                f'{100*(peak(p2)/peak(p1)-1):.2f}%。</strong> 这与主扫描两端的变化方向相反。'
                '线圈电流、边界和磁通都可调整，磁场几何与旋转变换也会改变。仅凭温密比例无法唯一确定自洽电流，'
                '也不能将主扫描的趋势解释为增大自举电流必然致稳。')
        +g.para('主扫描与对照两次求解的温密完全相同，但线圈电流各自优化。'
                f'两者的总环向磁通分别为 {p1["psi"]:.7f} 和 {p2["psi"]:.7f} Wb。'
                '这组比较可以检验结论对自由边界解的敏感性，不能据此判定固定线圈电流和磁通下的平衡是否唯一。')
        +g.para(f'中径碰撞率统一用 M = N = 128 的角向分辨率。与 96 阶相比，电子和离子结果的最大相对差为 {max96*100:.4f}%。'
                f'对差异大于 0.01% 的点加密至 192 和 256 阶，128 阶与两者的最大相对差分别为 {max192*100:.4f}% 和 {max256*100:.4f}%。')
        +'<details><summary>查看各候选平衡的温度倍率、电流与验收残差</summary>'
        +tab(['温度倍率 t','体力残差<br>10⁻³','边界峰值<br>%','Redl 残差<br>%','|ι| 中段范围','用途'],
             [[num(z['I']),num(z['t']),num(z['volume']*1000,4),num(z['boundary']*100,4),num(z['redl']*100,4),
               '–'.join(num(x,5) for x in z['iota_core_abs']),
               '主扫描' if z['main'] else '附加对照' if z['case']==p2['case'] else '候选'] for z in sample],
             '通过平衡验收的新增候选解，按净电流幅值排列')
        +g.para('体力与边界残差分别取两套网格上的较大值。候选平衡通过平衡验收不代表已确认其稳定性。')
        +'</details>')
    history = (
        g.h('previous','原有温密非递减约束下的六点对照')
        +g.para('两轮使用同一 1.4% 参考平衡、同一压强剖面和同一组物理验收条件。本轮取消了相对于 1.2% 的温密非递减要求。'
                '以下跨度为各自通过验收的最大值与最小值之差。由于扫描是离散的，端点不代表物理极限或装置电源能力。')
        +g.grid(['电流幅值','原六点范围<br>kA','本轮范围<br>kA','原跨度<br>kA','本轮跨度<br>kA','跨度倍数'],
                [['平行驱动贡献',f'{drive(previous[0]):.3f}–{drive(previous[-1]):.3f}',f'{drive(lo):.3f}–{drive(hi):.3f}',num(pp),num(dp),num(factor,2)],
                 ['Redl 净环向电流',f'{previous[0]["I"]:.3f}–{previous[-1]["I"]:.3f}',f'{lo["I"]:.3f}–{hi["I"]:.3f}',num(net0),num(net),num(net/net0,2)]],
                '两轮扫描的电流范围与跨度',True)
        +g.note(f'<strong>平行自举驱动对应的电流幅值跨度扩大到原来的 {factor:.2f} 倍。</strong>'
                f' 平行贡献为 {drive(lo):.3f}–{drive(hi):.3f} kA。计入压强梯度项后，图表采用的净环向电流幅值为 '
                f'{lo["I"]:.3f}–{hi["I"]:.3f} kA。{len(w)} 个平衡均有局部理想气球模不稳定区。')
        +g.sub('原扫描各点')
        +tab(['温度倍率 t','nₑ(0)<br>10¹⁹ m⁻³','Tₑ(0)<br>keV','|I<sub>∥</sub>|<br>kA','I<sub>eq</sub><br>kA','本征值峰值<br>10⁻⁶'],
             [[num(v['I'])+(' · 参考' if v['case']=='x0000' else ''),num(v['t'],6),num(v['n0'],5),
               num(v['T0'],6),num(drive(v)),num(v['eq_A']*.001),num(v['peak_lambda']*1e6,2)] for v in previous],
             '原六个平衡的温密、电流与局部气球模峰值'))
    next_steps = (
        g.h('handoff','为 M3D-C1 选取初始平衡')
        +g.para(f'优先比较低电流端、原参考点和高电流端，分别对应 |I<sub>Redl</sub>(1)| = {lo["I"]:.3f}、{ref["I"]:.3f}、{hi["I"]:.3f} kA。'
                '其他点可检验端点之间的变化是否连续。建议先在相同网格和耗散设置下检查初始平衡保持与线性阶段，再比较非线性饱和幅度及压强重分布。')
        +g.para('若进一步比较自举电流源项的演化，应在同一初态下对照固定背景电流与自洽更新两种处理，避免重复计入平衡已有的自举电流。'
                '本页仅包含 DESC 局部理想气球模结果，尚未计算 M3D-C1 线性增长率或非线性饱和。'))
    return (intro + nt + solve + render_series(g, operating=operating, rational=rational)
            + current + history + response + common + pair + next_steps
            + data_links(g, 'bootstrap.json', '温密倍率、电流分解、径向本征值与加密检查'))
