"""Case1 Method 2 path. Display only diagnostics computed from validated DESC states."""
from series import data_links, render_series, series_index


def render_transition(g):
    data=g.read(g.TRANSITION+'/path.json')
    path=data['records']
    ref,opt=path[0],path[-1]
    mid={p['xi']:p for p in path}
    xi=lambda t:format(t,'.3f').rstrip('0').rstrip('.')
    def number(x,d=3):
        return f'{x:.{d}f}'.replace('-','−')
    def scaled(l):
        return f'{l*1e6:+.3f}'.replace('-','−')
    def spans(s):
        return '<br>'.join('–'.join([xi5(a),xi5(b)]) if a!=b else xi5(a) for a,b in s) or '无'
    def xi5(x):return f'{x:.5f}'.rstrip('0').rstrip('.')
    def tab(cols,rows,title):
        return g.grid(['ξ']+cols,rows,title,True)
    assert ref['xi']==0 and opt['xi']==1 and opt['fine']['n']==0 and ref['fine']['n']>0
    assert all(a['common']['n']==a['fine']['n'] for a in path)
    bound=max(i for i,r in enumerate(path) if r['fine']['n'])
    last=path[bound];first=path[bound+1]
    a,b=xi(last['xi']),xi(first['xi'])
    title=f'在这条路径上，局部理想气球模的最后一个正峰出现在 ξ = {a}。从 ξ = {b} 起，各点的有效采样面均未检出正本征值。'
    lead=(
        g.para('从 Case1 名义 ⟨β⟩ = 1.4% 的'+g.link(g.D,'参考平衡','#stability')+'过渡到'+g.link(g.O2,'方法二终态')+
               '，温密剖面改变到什么程度时，局部理想气球模会转稳？本页沿给定的温密过渡路径比较九个平衡。')
        +series_index(g, inputs=[('path','端点与温密插值')],
                      calculation=[('solve','自由边界求解'),('series-residual','平衡残差'),('quality','双网格复核')],
                      analysis=[('sign','气球模转稳'),('resolution','窄峰复核'),('response','压强梯度与磁剪切')]))
    sign=(
        g.h('sign','局部理想气球模的转稳区间')
        +g.para('在每个磁面上，取各场线标签和气球模相位中的最大本征值 λ<sub>max</sub>(ρ)。只在 D<sub>Mercier</sub> &gt; 0 的磁面上判读。正值表示局部不稳定，灰叉标记未纳入统计的磁面。')
        +g.gallery(('peak','峰值随 ξ 的变化','参考网格与加密网格的局部理想气球模峰值'),('map','各平衡的径向稳定性','加密后的离散径向采样。红点表示正本征值，蓝点表示负本征值。'))
        +g.para('左图按实际 ξ 间距绘制，零点两侧分别使用线性刻度。右图将各平衡等距排列，保留真实的 ρ 坐标。')
        +tab(['41 面峰值<br>× 10⁻⁶','110 面峰值<br>× 10⁻⁶','峰值 ρ','正值面 / 有效面','正值采样范围 ρ'],
          [[xi(v['xi']),scaled(v['base']['peak']),scaled(v['fine']['peak']),xi5(v['fine']['at']),
           str(v['fine']['n'])+' / '+str(v['fine']['vis']),spans(v['fine']['spans'])] for v in path],'参考网格与加密后的气球模比较')
        +g.para(f'110 面峰值及其右侧各列取自加密网格。区间首尾是实际采样点，未插值求根。加密集中在原不稳定区，正值面数不代表径向宽度。全路径共有 {data["common"]} 个磁面始终满足 Mercier 正值条件，在这些共同磁面上重复统计，所有正值点均保留。')
        +g.note('<strong>'+title+'</strong> 到 ξ = 0.90，原来的宽峰已消失，但 ρ ≈ 0.54 处仍有窄峰。'))
    resolution=(
        g.h('resolution','弱磁剪切区的窄峰为何容易漏检')
        +g.para('保留原网格的 41 个径向点，在 0.50 ≤ ρ ≤ 0.75 加入步长 0.00625 的采样，再在 0.530 ≤ ρ ≤ 0.550 将步长缩至 0.0005。去掉重复位置后，每个平衡共有 110 个径向点。')
        +g.gallery(('balloon','局部本征值剖面 · 六个等间距状态'),('detail','终点附近的磁面 · ρ = 0.530 至 0.550'))
        +g.para('左图的正负半轴分别采用线性刻度，右图使用统一线性刻度。两图的纵轴单位分别为 10⁻³ 和 10⁻⁶。'))
    checks=data['checks']
    assert all((w[z]['peak']>0)==(mid[w['xi']]['fine']['peak']>0)
               for w in checks for z in ('40_16001','40_32001','80_32001','local'))
    resolution+=(
        g.para('ξ = 0.80 时，正值采样面分成两段。到 ξ = 0.90，外侧宽峰已降至零以下，但 ρ = 0.5380–0.5395 仍有窄峰。原网格中相邻的 ρ = 0.525 和 0.550 跨过了这一段，峰值也从加密后的 +16.045 × 10⁻⁶ 变成了粗网格上的 −2.196 × 10⁻⁶。')
        +g.sub('局部加密后，本征值的符号是否保持')
        +g.para('下表仅比较窄峰附近的最大本征值，单位为 10⁻⁶。第 2 至第 4 列取 α = ζ₀ = 0，在 0.535 ≤ ρ ≤ 0.541 上每隔 0.0001 采样。计算区间加倍时保持原步长。')
        +tab(['±40π<br>16 001 点','±40π<br>32 001 点','±80π<br>32 001 点','局部角度加密<br>±40π，32 001 点','峰值 ρ','峰值处 ŝ'],
           [[xi(w['xi']),*[scaled(w[z]['peak']) for z in ('40_16001','40_32001','80_32001','local')],xi5(w['local']['at']),number(w['local']['shear'],5)] for w in checks],
           '窄峰在三组沿场网格和局部角网格下的最大本征值')
        +g.para('角度加密在各窄峰周围取相邻的 13 个径向点，α ∈ [−π/16, π/16]，ζ₀ ∈ [−π/32, π/32]，各取 9 点。最后两列给出这组扫描的峰值位置和磁剪切。')
        +g.note('在 ξ = 0.94 和 0.95 两点，四种检查分别保持正号和负号。ξ = 0.95 的负值很小，应视为接近边际稳定。该结果限定在所选路径及有限场线长度内，相邻两点只能限定变号区间，无法给出精确的临界 ξ。'))
    m,o,d,low=g.mi,g.mo,g.mn,g.low
    t=m('ξ')
    def component(sym,sub):
        return low(sym,sub)
    def interp(sym):
        return component(sym,t)+g.E+g.br(d('1')+o('−')+t)+component(sym,d('0'))+o('+')+t+component(sym,d('1'))
    shape=g.tag('mover',m('X'),o('^'))
    axis=m('A')
    pathdef=(
        g.h('path','端点平衡与温密剖面插值')
        +g.para('ξ = 0 沿用参考平衡，ξ = 1 沿用方法二终态。两端直接读取原始解。先取 ξ = 0、0.2、0.4、0.6、0.8、1，再补充 0.90、0.94、0.95 三点。'
                'ξ 只表示温密剖面的过渡比例，不能据此推算放电时间或优化迭代次数。')
        +g.para('分别对密度和温度取 X = n 或 T。下标 0 和 1 表示两个端点，A 表示对应物理量的磁轴值，X̂ 表示除以各自轴值后的形状。')
        +g.eq(interp(shape),interp(axis),low(m('X'),t)+g.br(m('ρ'))+g.E+low(axis,t)+low(shape,t)+g.br(m('ρ')))
        +g.para('对每个 ξ，温密剖面及其轴值在求解前已全部确定。求解后从平衡文件逐项比对温密系数。电子和离子的温度相同、密度相同。温度以 eV 计，双组分总压强 p = 2 e n T。密度和温度的边轴比均为 0.01，压强的边轴比为 10⁻⁴。')
        +g.gallery(('nt','相对参考平衡的归一化形状变化 · 百分点'),('pressure','双组分总压强 · kPa'))
        +g.para('左图中密度用实线、温度用虚线。右图显示温密剖面相乘得到的实际压强。'))
    solve=(
        g.h('solve','固定温密，重建自由边界平衡')
        +g.para(f'仅对 {len(path)-2} 个中间点重新求解。几何和电磁量以端点插值为初值。固定线圈位置，联合调整线圈电流、LCFS 形状、等离子体电流剖面、总环向磁通和面电流势。')
        +g.para('沿用参考平衡的力平衡、BoundaryError 默认归一化、QA–Redl 自洽以及装置和运行约束，QA 与 Mercier 保留低权重。'
                '各点独立求解，靠近端点时加强步长限制。每个中间点接受两步联合修正，再复核环路电流与平衡残差。')
        +g.para('气球模仅在平衡验收后计算，不参与优化或选解。使用官方 DESC 0.17.4 的 <code>ideal ballooning lambda</code>。'
                '每个磁面取 32 个场线标签 α 和 33 个相位 ζ₀，沿场线从 −40π 到 40π 取 16 001 点。Mercier 及磁面标量采用 M = N = 64。'))
    axis_table=(
        g.sub('给定的轴值与自洽环向电流')
        +tab(['n₀<br>10¹⁹ m⁻³','T₀<br>keV','p₀<br>kPa','⟨β⟩<br>%','I<sub>tor</sub>(1)<br>kA','Ψ<br>Wb'],
             [[xi(v['xi']),number(v['n'],4),number(v['T'],5),number(v['p']),number(v['beta'],6),number(v['edge']),number(v['phi'],6)] for v in path],
             '给定的轴值与求解后的全局参数'))
    response=(
        g.h('response','在同一磁面比较压强梯度和磁剪切')
        +g.para('取加密后参考平衡最不稳定的位置 ρ* = 0.6375。固定归一化磁通坐标，逐点读取总压强梯度和磁剪切 ŝ = −(ρ/ι) dι/dρ。')
        +g.gallery(('gradient','总压强的负径向导数'),('shear','磁剪切剖面'))
        +tab(['−dp/dρ<br>kPa','ŝ','λ<sub>max</sub>(ρ*)<br>× 10⁻⁶','峰值位置 ρ','|ι| 范围<br>0.2 ≤ ρ ≤ 0.9'],
             [[xi(v['xi']),number(v['grad']),number(v['shear'],4),scaled(v['fixed']),xi5(v['fine']['at']),number(v['lo'],5)+'–'+number(v['hi'],5)] for v in path],
             '固定磁面上的局部变化与中间径向区的旋转变换')
        +g.para(f'从起点到终点，ρ* 处的 −dp/dρ 下降 {100*(1-opt["grad"]/ref["grad"]):.1f}%，磁剪切由 {ref["shear"]:.4f} 增至 {opt["shear"]:.4f}。在 ξ = 0.90 时，ρ* 上的本征值已为负，同时 ρ ≈ 0.54 仍有正值。只追踪原来最不稳定的磁面会提前判稳。剖面、几何和自洽电流一起变化，尚不能把致稳单独归因于其中一项。'))
    quality=(
        g.h('quality','双网格复核与平衡验收')
        +g.para('采用 L = M = N = 12 的 DESC 平衡和 12 阶面电流势。力残差取两套体积分辨率 43 和 55 中的较大值。边界三项分别取每场周期 128 × 128 和 192 × 192 两套网格中的最大局部归一化残差。定义见'+g.link(g.P,'DESC 数值精度')+'。')
        +tab(['归一化<br>力残差<br>× 10⁻⁴','法向场<br>最大 %','总压<br>最大 %','安培<br>最大 %','Redl<br>相对 %','R₀、A、G<br>最大偏差 %'],
             [[xi(v['xi']),number(v['F']*1e4),number(v['Bn']),number(v['Pt']),number(v['Amp']),number(v['redl']),number(v['rag'],4)] for v in path],
             '自由边界验收指标')
        +g.para('Redl 采用 QA 螺旋度 (1, 0)，比较平衡与 Redl 的 ⟨J·B⟩ 剖面。相对 L² 误差在 81 和 161 个径向点、dρ 和 d(ρ²) 两种积分权重中取最大值。R₀、A、G 分别以真空场值为基准。')
        +g.para('七个中间平衡的归一化体平均力残差均低于 10⁻³，三项边界残差的最大值均低于 0.28%，Redl 相对误差均低于 0.21%。各点也通过磁面嵌套、密度与碰撞率检查。'))
    return (lead + pathdef + solve + render_series(g, validation=quality, globals_table=axis_table)
            + sign + resolution + response
            + g.para('此处的气球模分析基于 DESC 嵌套磁面，不能据此判定磁岛宽度、全局模或非线性稳定性。')
            + data_links(g, 'path.json', '过渡点数据、径向本征值和 Mercier 掩码'))
